"""Check of the headers of the input scans, before a command submits its jobs.

A NIfTI header holds the voxel size and the position of the image in up to three places:

    pixdim   the voxel size field: three numbers in mm
    sform    a position matrix (from voxels to mm); the length of each of its columns is a voxel size
    qform    a second position: a rotation and a shift, which take their voxel size from pixdim

The position comes from the sform if it is marked as valid (code above 0), and from the qform otherwise: that is the rule of the NIfTI
standard, and NiftyReg and nibabel follow it. The voxel size comes from pixdim in some programs and from the matrix in others. When these
two disagree, each program works on another image: FreeSurfer's mri_convert, for example, rebuilds the position from pixdim and only
prints a warning, which moved images by up to 29 mm. A diffusion scan has to be 4D as well: some exports hold the slices of all volumes
stacked in one 3D image. The sessions with such a scan are stopped.

A sform and a qform that differ are allowed in NIfTI: the qform can hold the position in the scanner, and the sform the position in
another space. They only give a warning, because it can also be a mistake.

The header alone does not say which value is right, so nothing is corrected here and no file is changed. All commands that read scans call
``sessions_to_run`` once their files are known. It reads the first bytes of each file only, several files at a time, because a run can
have thousands of sessions on a network disk.

The rules come from ``gif_deidentification/header_check`` in leukoquant-experiments, which also stops on a difference between sform and
qform and can correct headers.
"""
from __future__ import annotations

import gzip
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Collection, Dict, List, Optional, Sequence, Tuple, Union

import nibabel as nib
import numpy as np
from nibabel.quaternions import fillpositive, quat2mat

SIZE_TOLERANCE = 1e-3      # mm; a larger difference between two voxel sizes is a contradiction
POSITION_TOLERANCE = 0.1   # mm; a larger distance between sform and qform at a corner of the image gives a warning
B0_MAX = 50.0              # b-values up to this one count as no diffusion weighting, as in dwi_utils.py
READERS = 16               # files read at the same time; the time goes into waiting for the disk

DOCS = "docs/api/index.md, 'Check of the scan headers'"

# One file per session ("" = none), or a list of files per session
FilesPerSession = Sequence[Union[str, Sequence[str]]]


class HeaderProblem(ValueError):
    """The scan must not be used; the message says why."""


# ── one scan ─────────────────────────────────────────────────────────────────

def check_scan(path: Union[str, Path], dwi: bool = False, single_b0_bval: str = "") -> str:
    """Raise a HeaderProblem if the NIfTI header of *path* contradicts itself or, for a diffusion scan (*dwi*), is not that of a series.

    Returns a warning if the scan can be used but its qform differs from the sform, and "" otherwise.

    *single_b0_bval*: the b-value file of the scan, where a single b0 volume is wanted next to the diffusion scan (``--topup auto``).
    Other formats are not looked at: DICOM archives are converted later, and .mgz files hold one position matrix only."""
    if not str(path).lower().endswith((".nii", ".nii.gz")):
        return ""
    header = _read_header(path)
    shape = header.get_data_shape()
    if len(shape) < 3 or min(shape) < 1:
        raise HeaderProblem(f"the image has no three dimensions (its size is {_times(shape)})")
    if dwi and not (single_b0_bval and _is_single_b0(single_b0_bval)):
        _check_series(shape)
    return _check_geometry(header, shape[:3])


def _read_header(path: Union[str, Path]) -> nib.Nifti1Header:
    """The header as it is in the file. nib.load() is not used, because it repairs some wrong values without saying so."""
    try:
        with open(path, "rb") as file:
            compressed = file.read(2) == b"\x1f\x8b"
            file.seek(0)
            start = (gzip.GzipFile(fileobj=file) if compressed else file).read(nib.Nifti2Header.sizeof_hdr)
    except (EOFError, zlib.error, gzip.BadGzipFile):
        start = b""  # a broken archive, reported below
    except OSError as error:
        raise HeaderProblem(f"the file cannot be opened ({error.strerror or error})") from None
    for kind, magic in ((nib.Nifti1Header, start[344:348] == b"n+1\0"), (nib.Nifti2Header, start[4:8] == b"n+2\0")):
        if magic and len(start) >= kind.sizeof_hdr:
            return kind(start[:kind.sizeof_hdr], check=False)
    raise HeaderProblem("this is not a readable NIfTI image")


def _check_series(shape: Tuple[int, ...]) -> None:
    """A diffusion scan has a fourth dimension with more than one volume."""
    if len(shape) != 4 or shape[3] < 2:
        raise HeaderProblem(
            f"the diffusion scan is not a 4D series of volumes (its size is {_times(shape)}). If the last number is very large, the export "
            "stacked the slices of all volumes in one 3D image. Convert the scan again from the DICOM files")


def _check_geometry(header: nib.Nifti1Header, shape: Tuple[int, ...]) -> str:
    """Voxel size field against the position matrix that programs read. Returns the warning about the other matrix (see check_scan)."""
    pixdim = np.array(header["pixdim"][1:4], dtype=float)
    has_sform, has_qform = int(header["sform_code"]) > 0, int(header["qform_code"]) > 0

    if not has_sform and not has_qform:
        raise HeaderProblem("neither the sform nor the qform is marked as valid, so the position of the image and its left and right "
                            "side are unknown")
    if not _is_size(pixdim):
        raise HeaderProblem(f"the voxel size field (pixdim) says {_mm(pixdim)}, which is not possible")
    if not has_sform:
        _qform_affine(header, pixdim)  # stops if the rotation is broken; its voxel size IS pixdim, so there is nothing to compare
        return ""

    sform = _sform_affine(header)
    size = _voxel_size(sform)
    if np.any(np.abs(pixdim - size) > SIZE_TOLERANCE):
        raise HeaderProblem(f"the voxel size field (pixdim) says {_mm(pixdim)}, but the position matrix (sform) says {_mm(size)}")
    if not has_qform:
        return ""
    try:
        qform = _qform_affine(header, size)
    except HeaderProblem as problem:
        return f"{problem}. The sform is used"
    # A qform cannot hold skew, and programs round a skewed matrix to a rotation in different ways. A distance no larger than the skew
    # itself is therefore expected.
    straight = _without_skew(sform)
    distance = _largest_distance(straight, qform, shape)
    if distance > POSITION_TOLERANCE + _largest_distance(sform, straight, shape):
        return f"sform and qform are up to {distance:.1f} mm apart. The sform is used"
    return ""


def _is_size(size: np.ndarray) -> bool:
    return bool(np.all(np.isfinite(size)) and np.all(size > 0))


def _voxel_size(affine: np.ndarray) -> np.ndarray:
    return np.linalg.norm(affine[:3, :3], axis=0)


def _sform_affine(header: nib.Nifti1Header) -> np.ndarray:
    affine = np.array(header.get_sform(), dtype=float)
    size = _voxel_size(affine)
    if not np.all(np.isfinite(affine)) or not _is_size(size) or abs(np.linalg.det(affine[:3, :3] / size)) < 1e-3:
        raise HeaderProblem("the sform is marked as valid, but its matrix holds zero, NaN or flat axes")
    return affine


def _qform_affine(header: nib.Nifti1Header, size: np.ndarray) -> np.ndarray:
    """The qform matrix for a given voxel size. pixdim[0] holds the direction of the third axis (0 means 1)."""
    turn = np.array([float(header[f"quatern_{x}"]) for x in "bcd"])
    shift = np.array([float(header[f"qoffset_{x}"]) for x in "xyz"])
    if not (np.all(np.isfinite(turn)) and np.all(np.isfinite(shift))):
        raise HeaderProblem("the qform is marked as valid, but it holds NaN or infinite numbers")
    try:
        # The numbers are stored with 7 digits, so their sum of squares can be slightly above 1
        rotation = quat2mat(fillpositive(turn, w2_thresh=-1e-5))
    except ValueError:
        raise HeaderProblem("the qform is marked as valid, but its numbers are not a rotation") from None
    direction = -1 if header["pixdim"][0] < 0 else 1
    affine = np.eye(4)
    affine[:3, :3] = rotation @ np.diag(size * [1, 1, direction])
    affine[:3, 3] = shift
    return affine


def _without_skew(affine: np.ndarray) -> np.ndarray:
    """The closest matrix whose axes are at right angles."""
    size = _voxel_size(affine)
    left, _, right = np.linalg.svd(affine[:3, :3] / size)
    result = affine.copy()
    result[:3, :3] = left @ right @ np.diag(size)
    return result


def _largest_distance(a: np.ndarray, b: np.ndarray, shape: Tuple[int, ...]) -> float:
    """Largest distance in mm between the positions that two matrices give to the corners of the image."""
    corners = np.array(np.meshgrid(*[(0, n - 1) for n in shape], [1])).reshape(4, -1)
    return float(np.linalg.norm(((a - b) @ corners)[:3], axis=0).max())


def _times(numbers: Sequence[int]) -> str:
    return " x ".join(str(n) for n in numbers)


def _mm(size: np.ndarray) -> str:
    return " x ".join(f"{value:.5g}" for value in size) + " mm"


# ── the sessions of a run ────────────────────────────────────────────────────

def sessions_to_run(subjects: Sequence[str], t1: Optional[FilesPerSession] = None, flair: Optional[FilesPerSession] = None,
                    dwi: Optional[FilesPerSession] = None, single_b0_bvals: Optional[Sequence[Sequence[str]]] = None,
                    reference: Collection[str] = ()) -> List[bool]:
    """Check the scans of every session: True for each session that can run, in the order of *subjects*.

    The stopped sessions and their problems are printed, and the warnings about scans that are used. The caller takes them out of its lists (``itertools.compress``).

    *t1*, *flair*, *dwi*: the files of each session, in the order of *subjects*.
    *single_b0_bvals*: the b-value file of each DWI ("" = none), as lists per session like *dwi*. Give it only where single b0 volumes
        are wanted next to the diffusion scan (``--topup auto``); they are accepted then.
    *reference*: the healthy sessions of the z-scores.

    Raises a ValueError if no session is left, or if a session of *reference* has a problem: without it the z-scores of all others would
    be calculated against another group."""
    # (session number, name of the scan, arguments of check_scan), one entry per file
    scans = [(i, name, (path, False, "")) for name, files in (("T1", t1), ("T2-FLAIR", flair)) for i, path in _files(files)]
    bvals = [bval for session in single_b0_bvals for bval in session] if single_b0_bvals else None
    scans += [(i, "DWI", (path, True, bvals[n] if bvals else "")) for n, (i, path) in enumerate(_files(dwi))]

    results = _check_all({arguments for _, _, arguments in scans})
    problems: Dict[int, List[str]] = {}
    warnings: List[str] = []
    for i, name, arguments in scans:
        problem, warning = results[arguments]
        if warning:
            warnings.append(f"  {subjects[i]}: {name} {arguments[0]}: {warning}")
        if problem:
            problems.setdefault(i, []).append(f"  {subjects[i]}: {name} {arguments[0]}\n    {problem}")

    if warnings:
        print(f"WARNING: {len(warnings)} scan(s) have a qform that differs from the sform. This does not stop their sessions, but check that "
              "it is intended.\n" + "\n".join(warnings), file=sys.stderr, flush=True)
    if problems:
        details = "\n".join(line for i in sorted(problems) for line in problems[i])
        advice = f"No file was changed. What to do: {DOCS}"
        healthy = [subjects[i] for i in sorted(problems) if subjects[i] in reference]
        if healthy:
            raise ValueError(f"The header of a scan is wrong in {len(healthy)} healthy session(s): {', '.join(healthy)}. All z-scores depend on "
                             f"them, so nothing was started. Correct these scans or remove the sessions from the healthy list.\n{details}\n{advice}")
        if len(problems) == len(subjects):
            raise ValueError(f"The header of a scan is wrong in every session, so nothing was started.\n{details}\n{advice}")
        print(f"WARNING: {len(problems)} of {len(subjects)} sessions are left out, because the header of a scan is wrong. The others run.\n"
              f"{details}\n{advice}", file=sys.stderr, flush=True)
    return [i not in problems for i in range(len(subjects))]


def _files(per_session: Optional[FilesPerSession]) -> List[Tuple[int, str]]:
    """(session number, file) of every file; sessions without one have none."""
    return [(i, str(path)) for i, entry in enumerate(per_session or [])
            for path in ([entry] if isinstance(entry, (str, Path)) else entry) if path]


def _check_all(scans: Collection[Tuple[str, bool, str]]) -> Dict[Tuple[str, bool, str], Tuple[str, str]]:
    """The problem and the warning that check_scan finds with each set of arguments ("" if there is none)."""
    def result(scan: Tuple[str, bool, str]) -> Tuple[str, str]:
        try:
            return "", check_scan(*scan)
        except HeaderProblem as error:
            return str(error), ""

    ordered = list(scans)
    with ThreadPoolExecutor(READERS) as readers:
        return dict(zip(ordered, readers.map(result, ordered)))


def _is_single_b0(bval_file: str) -> bool:
    """Whether a b-value file belongs to one volume without diffusion weighting."""
    try:
        values = [float(v) for v in Path(bval_file).read_text().split()]
    except (OSError, ValueError):
        return False
    return len(values) == 1 and values[0] <= B0_MAX
