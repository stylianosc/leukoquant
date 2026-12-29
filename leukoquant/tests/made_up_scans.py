"""Made-up scans for the tests: small images of random numbers with any header, also a wrong one. No participant data."""
import gzip
from pathlib import Path

import nibabel as nib
import numpy as np

SHAPE = (12, 14, 10)
SIZE = (0.95, 1.05, 1.10)
N_VOLUMES = 8


def rotation(degrees_x=0.0, degrees_z=0.0):
    """Rotation about x, then about z."""
    x, z = np.deg2rad([degrees_x, degrees_z])
    about_x = np.array([[1, 0, 0], [0, np.cos(x), -np.sin(x)], [0, np.sin(x), np.cos(x)]])
    about_z = np.array([[np.cos(z), -np.sin(z), 0], [np.sin(z), np.cos(z), 0], [0, 0, 1]])
    return about_z @ about_x


def affine_of(size=SIZE, turn=None, origin=(-60, -80, -40)):
    affine = np.eye(4)
    affine[:3, :3] = (np.eye(3) if turn is None else turn) @ np.diag(size)
    affine[:3, 3] = origin
    return affine


def write_scan(path, sform=None, *, qform=None, sform_code=1, qform_code=1, pixdim=None, shape=SHAPE, version=nib.Nifti1Image):
    """Write a scan and return its path. The header is consistent unless a field is given.

    ``pixdim`` goes into the raw bytes at the end, because nibabel would keep it in step with the affine."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    sform = affine_of() if sform is None else sform
    image = version(np.random.default_rng(0).integers(0, 1000, shape).astype(np.int16), None)
    image.header.set_qform(sform if qform is None else qform, qform_code)
    image.header.set_sform(sform, sform_code)
    raw = bytearray(image.to_bytes())
    if pixdim is not None:
        # Position of pixdim[1] in the file: 4-byte numbers in NIfTI-1, 8-byte numbers in NIfTI-2
        start, kind = (80, "<f4") if version is nib.Nifti1Image else (112, "<f8")
        new = np.asarray(pixdim, dtype=kind).tobytes()
        raw[start:start + len(new)] = new
    path.write_bytes(gzip.compress(bytes(raw), 1) if path.suffix == ".gz" else bytes(raw))
    return path


def write_dwi(path, bvals=(0,) + (1000,) * (N_VOLUMES - 1), **header):
    """Write a diffusion scan (4D unless ``shape`` is given) with its .bval and .bvec files, and return its path."""
    path = write_scan(path, **{"shape": SHAPE + (len(bvals),), **header})
    stem = path.name.split(".")[0]
    path.with_name(stem + ".bval").write_text(" ".join(map(str, bvals)) + "\n")
    path.with_name(stem + ".bvec").write_text("\n".join(" ".join("1" if b and row == 0 else "0" for b in bvals) for row in range(3)) + "\n")
    return path
