"""The header of every input scan is checked before a command submits its jobs.

First the check itself, then the real processor of every command that reads scans: only Snakemake and the downloads are replaced, and
the sessions in the config that Snakemake would get are compared. All scans are made up.
"""
import re
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import nibabel as nib
import numpy as np
import pytest
import yaml

from leukoquant.core import (
    bamos_processor, dti_processor, freesurfer_processor, gif_processor, metrics_processor, noddi_processor, process_all_processor,
    tracula_processor, zscore_processor,
)
from leukoquant.tests.made_up_scans import SHAPE, SIZE, affine_of, rotation, write_dwi, write_scan
from leukoquant.utils import scan_headers
from leukoquant.utils.scan_headers import HeaderProblem, check_scan, sessions_to_run

STACKED = (8, 8, 299)  # all slices of all volumes in one 3D image


# ── headers that are right ───────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["a.nii", "a.nii.gz"])
@pytest.mark.parametrize("version", [nib.Nifti1Image, nib.Nifti2Image])
@pytest.mark.parametrize("size, turn", [
    (SIZE, None),
    ((1, 1, 1), None),
    (SIZE, rotation(17, 8)),            # oblique scan
    ((0.9, 0.9, 5.0), rotation(12)),    # thick slices, oblique
    ((-0.95, 1.05, 1.10), None),        # left and right swapped (negative determinant)
])
@pytest.mark.parametrize("codes", [(1, 1), (1, 0), (0, 1), (4, 1)], ids=["both", "sform", "qform", "template"])
def test_consistent_header_is_accepted_and_the_file_not_touched(tmp_path, name, version, size, turn, codes):
    scan = write_scan(tmp_path / name, affine_of(size, turn), sform_code=codes[0], qform_code=codes[1], version=version)
    before = scan.read_bytes(), scan.stat().st_mtime_ns
    assert check_scan(scan) == ""
    assert (scan.read_bytes(), scan.stat().st_mtime_ns) == before
    assert [p.name for p in tmp_path.iterdir()] == [name]


def test_big_endian_header_is_accepted(tmp_path):
    header = nib.Nifti1Header(endianness=">")
    image = nib.Nifti1Image(np.zeros(SHAPE, dtype=np.int16), affine_of(SIZE, rotation(17)), header)
    nib.save(image, tmp_path / "a.nii")
    assert (tmp_path / "a.nii").read_bytes()[:4] == b"\0\0\x01\x5c"
    check_scan(tmp_path / "a.nii")


def test_t1_with_a_repeated_volume_is_accepted(tmp_path):
    """Some T1 exports hold the image twice; the jobs use the first volume (image_utils.select_first_frame)."""
    check_scan(write_scan(tmp_path / "a.nii", shape=SHAPE + (2,)))


def test_dwi_with_volumes_is_accepted(tmp_path):
    check_scan(write_dwi(tmp_path / "dwi.nii.gz"), dwi=True)


@pytest.mark.parametrize("name", ["DWI.zip", "T1.mgz", "dicom"])
def test_other_formats_are_not_looked_at(tmp_path, name):
    """A DICOM archive is converted in the job, and an .mgz file has one matrix only, so it cannot contradict itself."""
    (tmp_path / name).write_bytes(b"not NIfTI")
    check_scan(tmp_path / name, dwi=True)


def skewed(degrees=2.0):
    """An affine whose second axis leans over, as an affine registration can leave it."""
    lean = np.eye(3)
    lean[:2, 1] = np.sin(np.deg2rad(degrees)), np.cos(np.deg2rad(degrees))
    return affine_of(SIZE, rotation(6, 3) @ lean)


def kept_first_axis(affine):
    """The qform of a program that rounds a skewed affine in another way than nibabel: it keeps the first axis."""
    size = np.linalg.norm(affine[:3, :3], axis=0)
    turn, signs = np.linalg.qr(affine[:3, :3] / size)
    result = affine.copy()
    result[:3, :3] = turn @ np.diag(np.sign(np.diag(signs)) * size)
    return result


def test_skew_that_the_qform_cannot_hold_gives_no_warning(tmp_path):
    assert check_scan(write_scan(tmp_path / "a.nii", skewed(), qform=kept_first_axis(skewed()), shape=(60, 70, 50))) == ""


def test_only_the_start_of_the_file_is_read(tmp_path):
    """The check stays fast for large scans: a file that ends after its header passes."""
    scan = write_scan(tmp_path / "a.nii")
    scan.write_bytes(scan.read_bytes()[:352])
    check_scan(scan)


# ── headers with a warning: the session runs ─────────────────────────────────

@pytest.mark.parametrize("codes", [(1, 1), (2, 1), (4, 1)], ids=["scanner", "aligned", "template"])
@pytest.mark.parametrize("qform, distance", [
    (affine_of(SIZE, rotation(12)), "3."), (affine_of(SIZE, origin=(-60, -80, -35)), "5.0 mm"), (affine_of((-0.95, 1.05, 1.10)), "20.9 mm"),
    (affine_of(SIZE, origin=(-60, -80, -39.8)), "0.2 mm"),
], ids=["turned", "moved", "mirrored", "slightly moved"])
def test_different_sform_and_qform_only_warn(tmp_path, codes, qform, distance):
    """NIfTI allows it: the qform can hold the position in the scanner, and the sform the position in another space."""
    warning = check_scan(write_scan(tmp_path / "a.nii", qform=qform, sform_code=codes[0], qform_code=codes[1]))
    assert "sform and qform" in warning and distance in warning


def test_different_qform_of_a_skewed_image_warns_too(tmp_path):
    assert "sform and qform" in check_scan(write_scan(tmp_path / "a.nii", skewed(), qform=affine_of(SIZE, rotation(20, 3)), shape=(60, 70, 50)))


@pytest.mark.parametrize("numbers", [[np.nan] * 3, [3.0] * 3])
def test_broken_qform_next_to_a_good_sform_warns(tmp_path, numbers):
    """Programs read the sform here."""
    assert "qform" in check_scan(overwrite(write_scan(tmp_path / "a.nii"), QFORM_ROTATION, numbers))


# ── headers that stop the session ────────────────────────────────────────────

def assert_stops(scan, *words, dwi=False):
    before = scan.read_bytes()
    with pytest.raises(HeaderProblem) as problem:
        check_scan(scan, dwi=dwi)
    for word in words:
        assert word in str(problem.value)
    assert scan.read_bytes() == before


@pytest.mark.parametrize("name", ["a.nii", "a.nii.gz"])
@pytest.mark.parametrize("version", [nib.Nifti1Image, nib.Nifti2Image])
@pytest.mark.parametrize("codes", [(1, 1), (1, 0), (4, 0)])
@pytest.mark.parametrize("turn", [None, rotation(17, 8)])
def test_voxel_size_against_position_matrix(tmp_path, name, version, codes, turn):
    """The case that FreeSurfer's mri_convert turns into a shifted image: 1 mm in pixdim, another size in the sform."""
    scan = write_scan(tmp_path / name, affine_of(SIZE, turn), sform_code=codes[0], qform_code=codes[1], pixdim=(1, 1, 1), version=version)
    assert_stops(scan, "1 x 1 x 1 mm", "0.95 x 1.05 x 1.1 mm", "pixdim", "sform")


def test_small_difference_in_one_axis_is_shown_with_enough_digits(tmp_path):
    scan = write_scan(tmp_path / "a.nii", affine_of((1, 1, 1.002)), pixdim=(1, 1, 1))
    assert_stops(scan, "1 x 1 x 1 mm", "1 x 1 x 1.002 mm")


@pytest.mark.parametrize("sform_code", [0, 1])
@pytest.mark.parametrize("pixdim", [(0, 0, 0), (-0.95, 1.05, 1.1), (np.nan, 1.05, 1.1), (0.95, np.inf, 1.1)])
def test_impossible_voxel_size(tmp_path, sform_code, pixdim):
    assert_stops(write_scan(tmp_path / "a.nii", sform_code=sform_code, pixdim=pixdim), "pixdim")


def test_no_valid_position_matrix(tmp_path):
    assert_stops(write_scan(tmp_path / "a.nii", sform_code=0, qform_code=0), "neither")


def overwrite(scan, start, numbers):
    """Put 4-byte numbers into the header of a NIfTI-1 file."""
    raw = bytearray(scan.read_bytes())
    new = np.array(numbers, "<f4").tobytes()
    raw[start:start + len(new)] = new
    scan.write_bytes(raw)
    return scan


SFORM_ROW, QFORM_ROTATION = 280, 256  # where these fields start in the file


@pytest.mark.parametrize("numbers", [[np.nan] * 3, [0.0] * 3])
def test_broken_sform(tmp_path, numbers):
    assert_stops(overwrite(write_scan(tmp_path / "a.nii"), SFORM_ROW, numbers), "sform")


def test_sform_with_a_zero_column(tmp_path):
    """As in the stacked exports of EPAD, whose third column is zero."""
    scan = write_scan(tmp_path / "a.nii")
    for row in range(3):
        overwrite(scan, SFORM_ROW + 16 * row + 8, [0.0])
    assert_stops(scan, "sform")


@pytest.mark.parametrize("numbers", [[np.nan] * 3, [3.0] * 3])
def test_broken_qform_without_an_sform(tmp_path, numbers):
    """Programs read the qform when there is no sform."""
    assert_stops(overwrite(write_scan(tmp_path / "a.nii", sform_code=0), QFORM_ROTATION, numbers), "qform")


@pytest.mark.parametrize("name", ["a.nii", "a.nii.gz"])
@pytest.mark.parametrize("content", [b"", b"no image" * 100, b"\x1f\x8b broken gzip"])
def test_not_a_nifti_file(tmp_path, name, content):
    (tmp_path / name).write_bytes(content)
    assert_stops(tmp_path / name, "NIfTI")


def test_cut_off_gzip_file(tmp_path):
    scan = write_scan(tmp_path / "a.nii.gz")
    scan.write_bytes(scan.read_bytes()[:40])
    assert_stops(scan, "NIfTI")


def test_missing_file(tmp_path):
    with pytest.raises(HeaderProblem, match="cannot be opened"):
        check_scan(tmp_path / "a.nii")


def test_slices_of_all_volumes_stacked_in_one_3d_image(tmp_path):
    assert_stops(write_dwi(tmp_path / "dwi.nii.gz", shape=STACKED), "8 x 8 x 299", "4D", "stacked", dwi=True)


@pytest.mark.parametrize("shape", [SHAPE, SHAPE + (1,), SHAPE + (1, 8)])
def test_dwi_without_a_series_of_volumes(tmp_path, shape):
    assert_stops(write_dwi(tmp_path / "dwi.nii.gz", shape=shape), "4D", dwi=True)


# ── lists of sessions ────────────────────────────────────────────────────────

SESSIONS = ["sub-1", "sub-10", "sub-02/sub-02-ses-01"]


def test_only_the_session_with_the_problem_is_stopped(tmp_path, capsys):
    t1 = [str(write_scan(tmp_path / s / "T1.nii.gz", pixdim=(1, 1, 1) if s == "sub-10" else None)) for s in SESSIONS]
    assert sessions_to_run(SESSIONS, t1=t1) == [True, False, True]
    message = capsys.readouterr().err
    assert "1 of 3 sessions" in message and "sub-10: T1 " + t1[1] in message and "1 x 1 x 1 mm" in message
    assert "sub-02" not in message


def test_nothing_is_printed_when_all_headers_are_right(tmp_path, capsys):
    t1 = [str(write_scan(tmp_path / s / "T1.nii.gz")) for s in SESSIONS]
    assert sessions_to_run(SESSIONS, t1=t1) == [True] * 3
    captured = capsys.readouterr()
    assert captured.out == captured.err == ""


def test_sessions_with_a_warning_run(tmp_path, capsys):
    scans = [write_scan(tmp_path / f"{i}.nii", qform=affine_of(origin=(-60, -80, -40 + shift))) for i, shift in enumerate((0, 0.3, 8))]
    assert sessions_to_run(["a", "b", "c"], t1=scans, reference=["c"]) == [True, True, True]
    printed = capsys.readouterr().err
    assert "WARNING: 2 scan(s)" in printed and "left out" not in printed
    assert f"b: T1 {scans[1]}: " in printed and "0.3 mm" in printed and f"c: T1 {scans[2]}: " in printed and "8.0 mm" in printed
    assert "a: T1" not in printed


def test_every_problem_of_a_session_is_listed(tmp_path, capsys):
    good, bad = write_scan(tmp_path / "good.nii"), write_scan(tmp_path / "bad.nii", pixdim=(1, 1, 1))
    stacked = write_dwi(tmp_path / "dwi.nii", shape=STACKED)
    keep = sessions_to_run(["a", "b"], t1=[str(good), str(bad)], flair=["", str(bad)], dwi=[[], [str(good), str(stacked)]])
    assert keep == [True, False]
    message = capsys.readouterr().err
    assert [message.count(f"b: {scan} ") for scan in ("T1", "T2-FLAIR", "DWI")] == [1, 1, 2]


def test_run_stops_when_no_session_is_left(tmp_path):
    bad = str(write_scan(tmp_path / "bad.nii", pixdim=(1, 1, 1)))
    with pytest.raises(ValueError, match=r"(?s)sub-1.*pixdim"):
        sessions_to_run(["sub-1"], t1=[bad])


def test_problem_in_the_reference_group_stops_the_run(tmp_path):
    """Leaving out a healthy session would change the z-scores of everybody."""
    good, bad = str(write_scan(tmp_path / "good.nii")), str(write_scan(tmp_path / "bad.nii", pixdim=(1, 1, 1)))
    with pytest.raises(ValueError, match=r"(?s)healthy.*h1"):
        sessions_to_run(["a", "h1"], t1=[good, bad], reference=["h1"])
    assert sessions_to_run(["a", "h1"], t1=[bad, good], reference=["h1"]) == [False, True]


@pytest.mark.parametrize("bvals, accepted", [((0,), True), ((5,), True), ((1000,), False), ((0, 1000, 1000), False)])
def test_single_b0_volume_is_accepted_only_for_topup(tmp_path, bvals, accepted):
    """With --topup auto TRACULA takes single b0 volumes of the opposite phase-encoding direction."""
    main, b0 = write_dwi(tmp_path / "dwi.nii.gz"), write_dwi(tmp_path / "b0.nii.gz", bvals, shape=SHAPE)
    dwi = [[str(main), str(b0)], [str(main)]]
    files = [[str(p).replace(".nii.gz", ".bval") for p in session] for session in dwi]
    assert sessions_to_run(["a", "b"], dwi=dwi, single_b0_bvals=files) == [accepted, True]
    assert sessions_to_run(["a", "b"], dwi=dwi) == [False, True]


def test_a_scan_of_several_sessions_is_read_once(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(scan_headers, "check_scan", lambda *arguments: calls.append(arguments[:2]) or "")
    assert sessions_to_run(["a", "b"], t1=["x.nii", "x.nii"], dwi=["y.nii", "y.nii"]) == [True, True]
    assert sorted(calls) == [("x.nii", False), ("y.nii", True)]


# ── every command ────────────────────────────────────────────────────────────

BAD_HEADER = dict(pixdim=(1, 1, 1))


@pytest.fixture
def scans(tmp_path):
    """T1, T2-FLAIR and DWI with right headers for all sessions, and the outputs that some commands start from."""
    root = tmp_path / "scans"
    for s in SESSIONS:
        write_scan(root / s / "T1/I1.nii.gz")
        write_scan(root / s / "FLAIR/I2.nii.gz")
        write_dwi(root / s / "DWI/I3.nii.gz")
        write_scan(root / s / "fa.nii.gz")
        (root / s / "gif").mkdir()
        (root / s / "tracts/lh.cst").mkdir(parents=True)
        (root / s / "tracts/lh.cst/path.pd.nii.gz").touch()
    return root


@pytest.fixture
def launch(tmp_path, scans, monkeypatch):
    """Run a command for all sessions, without Snakemake; return the config that Snakemake would get, or None if it never started."""
    configs = []

    def fake_run(command, **_):
        path = next(a for a in command if a.startswith("--configfile=")).split("=", 1)[1]
        configs.append(yaml.safe_load(Path(path).read_text()))
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr("subprocess.run", fake_run)
    for module in (bamos_processor, dti_processor, freesurfer_processor, gif_processor, metrics_processor, noddi_processor,
                   tracula_processor, zscore_processor):
        monkeypatch.setattr(module, "ensure_container", lambda *a, **k: None)
    for module in (freesurfer_processor, metrics_processor, tracula_processor, process_all_processor):
        monkeypatch.setattr(module, "_resolve_fs_license", lambda *a, **k: tmp_path)
    monkeypatch.setattr(gif_processor, "_resolve_gif_home", lambda *a, **k: tmp_path)
    monkeypatch.setattr(process_all_processor, "_resolve_gif_home", lambda *a, **k: tmp_path)
    monkeypatch.setattr(bamos_processor, "_find_gif_home_dir", lambda *a, **k: None)
    (tmp_path / "db_FLAIR_mri_reface").mkdir()
    (tmp_path / "db_FLAIR_mri_reface/db.xml").touch()

    # process-all starts Snakemake through its Python interface
    api = MagicMock()
    api.return_value.__enter__.return_value.workflow.side_effect = lambda **k: (
        configs.append(yaml.safe_load(k["config_settings"].configfiles[0].read_text())) or MagicMock())
    monkeypatch.setattr(process_all_processor, "SnakemakeApi", api)

    listed = tmp_path / "subjects.txt"
    listed.write_text("\n".join(SESSIONS) + "\n")

    def _launch(command, sessions=str(listed), **more):
        COMMANDS[command](subjects=sessions, scans=str(scans), out=str(tmp_path / "out"), tmp=tmp_path, **more)
        return configs[-1] if configs else None

    return _launch


def _gif(tmp):
    """A GIF processor with a folder of its own, because it makes every file of its GIF folder executable."""
    (tmp / "external/gif").mkdir(parents=True, exist_ok=True)
    (tmp / "external/gif/GIF_200826.sh").touch()
    return gif_processor.GIFProcessor(external_dir=str(tmp / "external"))


def _process_all(subjects, scans, out, tmp, **more):
    process_all_processor.ProcessAllProcessor().run_process_all(**{**dict(
        subject_input=subjects, t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz", flair_pattern=f"{scans}/{{subject}}/FLAIR/I*.nii.gz",
        dwi_pattern=f"{scans}/{{subject}}/DWI/I*.nii.gz", bvecs_pattern="", bvals_pattern="", mask_pattern=None, output_dir=out), **more})


def _dti_or_noddi(run):
    return lambda subjects, scans, out, tmp: run(
        subject_input=subjects, dwi_pattern=f"{scans}/{{subject}}/DWI/I*.nii.gz", mask_pattern="",
        bvecs_pattern=f"{scans}/{{subject}}/DWI/I*.bvec", bvals_pattern=f"{scans}/{{subject}}/DWI/I*.bval", output_dir=out)


def _zscore(subjects, scans, out, tmp, healthy=SESSIONS[:1]):
    (tmp / "healthy.txt").write_text("\n".join(healthy))
    (tmp / "targets.txt").write_text("\n".join(s for s in SESSIONS if s not in healthy))
    (tmp / "demographics.csv").touch()
    zscore_processor.ZScoreProcessor().run_zscore(
        healthy_subjects_list=str(tmp / "healthy.txt"), target_subjects_list=str(tmp / "targets.txt"),
        demographics_csv=str(tmp / "demographics.csv"), t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz",
        dwi_pattern=f"{scans}/{{subject}}/DWI/I*.nii.gz", metrics={"dti_fa": f"{scans}/{{subject}}/fa.nii.gz"}, output_dir=out)


COMMANDS = {
    "process-gif": lambda subjects, scans, out, tmp: _gif(tmp).run_gif(
        subject_input=subjects, output_dir=out, t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz"),
    "process-gif, T2-FLAIR": lambda subjects, scans, out, tmp: _gif(tmp).run_gif(
        subject_input=subjects, output_dir=out, flair_pattern=f"{scans}/{{subject}}/FLAIR/I*.nii.gz"),
    "process-bamos": lambda subjects, scans, out, tmp: bamos_processor.BaMoSProcessor().run_bamos(
        subject_input=subjects, t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz", flair_pattern=f"{scans}/{{subject}}/FLAIR/I*.nii.gz",
        output_dir=out, gif_results_pattern=f"{scans}/{{subject}}/gif"),
    "process-recon": lambda subjects, scans, out, tmp: freesurfer_processor.FreeSurferProcessor().run_recon_all(
        subject_input=subjects, t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz", output_dir=out),
    "process-dti": _dti_or_noddi(lambda **k: dti_processor.DTIProcessor().run_dti(**k)),
    "process-noddi": _dti_or_noddi(lambda **k: noddi_processor.NODDIProcessor().run_noddi(**k)),
    "process-tracula": lambda subjects, scans, out, tmp, **more: tracula_processor.TraculaProcessor().run_tracula(
        subject_input=subjects, output_dir=out, dwi_pattern=f"{scans}/{{subject}}/DWI/I*.nii.gz",
        t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz", **more),
    "process-metrics": lambda subjects, scans, out, tmp: metrics_processor.MetricsProcessor().run_metrics(
        subject_input=subjects, tractography_path=f"{scans}/{{subject}}/tracts:*/path.pd.nii.gz", t1_path=f"{scans}:T1/I*.nii.gz",
        dwi_path=f"{scans}/{{subject}}/DWI/I*.nii.gz", lesion_path=None, metrics=None, tract_mode="tractography-atlas", output_dir=out),
    "process-zscore": _zscore,
    "process-all": _process_all,
}

# The scans that each command reads
READS = {
    "process-gif": ["T1"], "process-gif, T2-FLAIR": ["T2-FLAIR"], "process-bamos": ["T1", "T2-FLAIR"], "process-recon": ["T1"],
    "process-dti": ["DWI"], "process-noddi": ["DWI"], "process-tracula": ["T1", "DWI"], "process-metrics": ["T1", "DWI"],
    "process-zscore": ["T1", "DWI"], "process-all": ["T1", "T2-FLAIR", "DWI"],
}
FILES = {"T1": "T1/I1.nii.gz", "T2-FLAIR": "FLAIR/I2.nii.gz", "DWI": "DWI/I3.nii.gz"}
BAD = "sub-10"


def sessions_of(config):
    """The sessions of a run: the z-score config names a file with the targets, all others hold the list."""
    if "target_subjects_list" in config and "subjects" not in config:
        return Path(config["target_subjects_list"]).read_text().split()
    return config.get("subjects") or config["subject_id"]


@pytest.mark.parametrize("command", COMMANDS)
def test_sessions_with_right_headers_all_run(launch, capsys, command):
    expected = SESSIONS[1:] if command == "process-zscore" else SESSIONS
    assert sessions_of(launch(command)) == expected
    assert "header" not in capsys.readouterr().err


@pytest.mark.parametrize("command, scan", [(c, s) for c in COMMANDS for s in READS[c]])
def test_session_with_a_bad_header_is_stopped_and_the_others_run(launch, scans, capsys, command, scan):
    bad = scans / BAD / FILES[scan]
    (write_dwi if scan == "DWI" else write_scan)(bad, **BAD_HEADER)
    config = launch(command)
    healthy = SESSIONS[:1] if command == "process-zscore" else []
    assert sessions_of(config) == [s for s in SESSIONS if s != BAD and s not in healthy]
    assert str(bad) not in yaml.safe_dump(config, width=10_000)
    message = capsys.readouterr().err
    assert f"{BAD}: {scan} {bad}" in message and "pixdim" in message


@pytest.mark.parametrize("command", [c for c in COMMANDS if "DWI" in READS[c]])
def test_stacked_dwi_is_stopped_by_every_command_that_reads_dwi(launch, scans, capsys, command):
    write_dwi(scans / BAD / FILES["DWI"], shape=STACKED)
    assert BAD not in sessions_of(launch(command))
    assert "stacked" in capsys.readouterr().err


@pytest.mark.parametrize("command", COMMANDS)
def test_lists_of_the_config_stay_in_step(launch, scans, command):
    """Every per-session list has one entry per remaining session, and it belongs to that session."""
    scan = READS[command][0]
    (write_dwi if scan == "DWI" else write_scan)(scans / BAD / FILES[scan], **BAD_HEADER)
    config = launch(command)
    sessions = sessions_of(config)
    for key, value in config.items():
        if isinstance(value, list) and value and re.search(r"(_files|_file|_imgs|_paths|_list)(_singularity)?$", key):
            assert len(value) == len(sessions), key
            for session, entry in zip(sessions, value):
                for path in entry if isinstance(entry, list) else [entry]:
                    assert not path or path.startswith("/gif_input") or f"/{session}/" in path or path.endswith(f"/{session}"), key


@pytest.mark.parametrize("command", [c for c in COMMANDS if c != "process-zscore"])
def test_no_job_is_submitted_when_no_session_is_left(launch, scans, command):
    for scan in READS[command]:
        (write_dwi if scan == "DWI" else write_scan)(scans / BAD / FILES[scan], **BAD_HEADER)
    with pytest.raises(ValueError, match="pixdim"):
        assert launch(command, sessions=BAD) is None


def test_gif_does_not_check_a_flair_that_it_does_not_read(launch, scans, tmp_path):
    """With --t1 and --flair, GIF uses the T1 only."""
    write_scan(scans / BAD / FILES["T2-FLAIR"], **BAD_HEADER)
    _gif(tmp_path).run_gif(
        subject_input=BAD, output_dir=str(tmp_path / "out"), t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz",
        flair_pattern=f"{scans}/{{subject}}/FLAIR/I*.nii.gz")


def test_tracula_does_not_check_the_t1_of_a_finished_recon(launch, scans, tmp_path):
    write_scan(scans / BAD / FILES["T1"], **BAD_HEADER)
    recon = tmp_path / "recon" / BAD / "recon-all/outputs/mri"
    recon.mkdir(parents=True)
    (recon / "aparc+aseg.mgz").touch()
    config = launch("process-tracula", freesurfer_recon_dir=str(tmp_path / "recon"))
    assert config["subjects"] == SESSIONS and sorted(config["needs_recon"]) == sorted(s for s in SESSIONS if s != BAD)


def test_tracula_drops_a_stopped_session_from_the_recon_runs(launch, scans):
    write_scan(scans / BAD / FILES["T1"], **BAD_HEADER)
    config = launch("process-tracula")
    assert BAD not in config["needs_recon"] and BAD not in config["recon_dirs"]


@pytest.mark.parametrize("command", ["process-tracula", "process-all"])
def test_topup_accepts_the_single_b0_volumes(launch, scans, command):
    write_dwi(scans / BAD / "DWI/I4.nii.gz", bvals=(0,), shape=SHAPE)
    assert sessions_of(launch(command, topup="auto")) == SESSIONS
    assert sessions_of(launch(command, topup="none")) == [s for s in SESSIONS if s != BAD]


def test_dwi_without_gradient_files_is_skipped_as_before_and_not_checked(launch, scans):
    write_scan(scans / BAD / "DWI/I4.nii.gz", shape=STACKED)
    assert sessions_of(launch("process-all")) == SESSIONS


def test_metrics_finds_a_t1_in_a_deeper_folder(launch, scans, tmp_path):
    """The job searches the whole folder of the session (``find``), so the check does the same."""
    write_scan(scans / BAD / FILES["T1"], **BAD_HEADER)
    metrics_processor.MetricsProcessor().run_metrics(
        subject_input=str(tmp_path / "subjects.txt"), tractography_path=f"{scans}/{{subject}}/tracts:*/path.pd.nii.gz",
        t1_path=f"{scans}/{{subject}}:I1.nii.gz", dwi_path=None, lesion_path=None, metrics=None, tract_mode="tractography-atlas",
        output_dir=str(tmp_path / "out"))
    assert yaml.safe_load((tmp_path / "out/metrics_config.yaml").read_text())["subjects"] == [s for s in SESSIONS if s != BAD]


@pytest.mark.parametrize("skip_zscore, stops", [(False, True), (True, False)])
def test_process_all_with_a_bad_healthy_session(launch, scans, tmp_path, skip_zscore, stops):
    (tmp_path / "healthy.txt").write_text(BAD + "\n")
    write_scan(scans / BAD / FILES["T1"], **BAD_HEADER)
    more = dict(healthy_list=str(tmp_path / "healthy.txt"), skip_zscore=skip_zscore)
    if stops:
        with pytest.raises(ValueError, match="healthy"):
            launch("process-all", **more)
    else:
        assert sessions_of(launch("process-all", **more)) == [s for s in SESSIONS if s != BAD]


def test_zscore_with_a_bad_healthy_session(launch, scans):
    write_scan(scans / BAD / FILES["T1"], **BAD_HEADER)
    with pytest.raises(ValueError, match="healthy"):
        launch("process-zscore", healthy=[BAD])


def test_zscore_keeps_the_list_of_the_user(launch, scans, tmp_path):
    write_scan(scans / BAD / FILES["T1"], **BAD_HEADER)
    config = launch("process-zscore")
    assert (tmp_path / "targets.txt").read_text().split() == SESSIONS[1:]
    assert config["target_subjects_list"] != str(tmp_path / "targets.txt")


def test_zscore_in_t1_space_does_not_read_the_dwi(launch, scans, tmp_path):
    """The DWI is only an input when the maps or the results are in DWI space."""
    write_dwi(scans / BAD / FILES["DWI"], **BAD_HEADER)
    launch("process-zscore")  # writes the lists of the sessions
    zscore_processor.ZScoreProcessor().run_zscore(
        healthy_subjects_list=str(tmp_path / "healthy.txt"), target_subjects_list=str(tmp_path / "targets.txt"),
        demographics_csv=str(tmp_path / "demographics.csv"), t1_pattern=f"{scans}/{{subject}}/T1/I*.nii.gz",
        dwi_pattern=f"{scans}/{{subject}}/DWI/I*.nii.gz", metrics={"dti_fa": f"{scans}/{{subject}}/fa.nii.gz"},
        output_dir=str(tmp_path / "out_t1"), metric_space="t1")
    assert sessions_of(yaml.safe_load((tmp_path / "out_t1/z_score_config.yaml").read_text())) == SESSIONS[1:]
