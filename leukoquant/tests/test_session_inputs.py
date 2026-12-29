"""Standalone process-metrics and process-tract-qc read only the folder of the session they work on.

Until 2.4.0 two inputs of process-metrics (tractography and metric maps) reached metrics_calc.sh as the folder of ALL sessions when
the path had no {subject}. The script searches that folder with ``find``, so the tracts and maps of other people were used. With
{subject} in the path the container did not start, because the folder with the literal name "{subject}" was mounted.

The tests run the real processor with Snakemake and the container replaced, load the config it writes into the real Python part of the
workflow, and follow the paths that the job would get back to the host through the mounts of the Snakemake command. What the same
``find`` as in metrics_calc.sh returns there is compared with the files of the session.
"""
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from leukoquant.core import metrics_processor, tract_qc_processor
from leukoquant.tests.made_up_scans import write_scan
from leukoquant.utils import container_utils
from leukoquant.utils.metrics_utils import resolve_t1_candidates

WORKFLOWS = Path(__file__).resolve().parents[1] / "workflow" / "workflows"
REPO = Path(__file__).resolve().parents[2]

# "sub-1" is part of the names of the others, and the last one is a session ID of two folders.
SESSIONS = ["sub-1", "sub-10", "sub-02/sub-02-ses-01"]

FILES = {
    "tractography": "tracula/{s}/tracula-freesurfer/outputs/dpath/lh.cst/path.pd.nii.gz",
    "trk": "tracula/{s}/tracula-freesurfer/outputs/dpath/lh.cst/path.pd.trk",
    "t1": "scans/{s}/T1/I1.nii.gz",
    "dwi": "scans/{s}/DWI/I2.zip",
    "wmh": "bamos/{s}/bamos/outputs/CorrectLesion.nii.gz",
    "dti_fa": "dti/{s}/dti/outputs/fa.nii.gz",
}

# The same inputs written in every supported form.
FORMS = {
    "folder of all sessions": dict(
        tractography="tracula:tracula-freesurfer/outputs/dpath/*/path.pd.nii.gz:dwi", t1="scans:T1/I*.nii.gz:t1",
        dwi="scans:/DWI/I*.zip", wmh="bamos:bamos/outputs/CorrectLesion.nii.gz:t1", dti_fa="dti:fa.nii.gz:dwi"),
    "{subject} in the folder": dict(
        tractography="tracula/{subject}/tracula-freesurfer/outputs:dpath/*/path.pd.nii.gz:dwi", t1="scans/{subject}:T1/I*.nii.gz",
        dwi="scans/{subject}/DWI:I*.zip:dwi", wmh="bamos/{subject}:CorrectLesion.nii.gz", dti_fa="dti/{subject}:fa.nii.gz:dwi"),
    "{subject} in the pattern": dict(
        tractography="tracula:{subject}/tracula-freesurfer/outputs/dpath/*/path.pd.nii.gz:dwi", t1="scans:/{subject}/T1/I*.nii.gz",
        dwi="scans:{subject}/DWI/I*.zip", wmh="bamos:{subject}/bamos/outputs/CorrectLesion.nii.gz:t1",
        dti_fa="dti:{subject}/dti/outputs/fa.nii.gz:dwi"),
    "plain path": dict(
        tractography="tracula/{subject}/tracula-freesurfer/outputs/dpath/*/path.pd.nii.gz", t1="scans/{subject}/T1/I*.nii.gz",
        dwi="scans/{subject}/DWI/I*.zip:", wmh="bamos/{subject}/bamos/outputs/CorrectLesion.nii.gz",
        dti_fa="dti/{subject}/dti/outputs/fa.nii.gz"),
}


@pytest.fixture
def results(tmp_path):
    root = tmp_path / "results"
    for session in SESSIONS:
        for pattern in FILES.values():
            f = root / pattern.format(s=session)
            f.parent.mkdir(parents=True, exist_ok=True)
            f.touch()
        write_scan(root / FILES["t1"].format(s=session))  # its header is checked before the run
    return root


@pytest.fixture
def launch(tmp_path, monkeypatch):
    """Run a processor without Snakemake or a container; return the config of the run and the mounts {container: host}."""
    commands = []

    def fake_run(cmd, **kwargs):
        commands.append(cmd)
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    for module in (metrics_processor, tract_qc_processor):
        monkeypatch.setattr(module, "ensure_container", lambda *a, **k: None)
        monkeypatch.setattr(module.subprocess, "run", fake_run)
    license_dir = tmp_path / "license"
    license_dir.mkdir()
    monkeypatch.setattr(metrics_processor, "_resolve_fs_license", lambda *a, **k: license_dir)

    def _launch(call, sessions, **kwargs):
        subjects = tmp_path / "subjects.txt"
        subjects.write_text("\n".join(sessions) + "\n")
        out = tmp_path / "out"
        out.mkdir(exist_ok=True)
        call(subject_input=str(subjects), **{"output_dir": str(out), **kwargs})
        monkeypatch.undo()  # the real subprocess is needed again for ``find``
        command = commands[-1]
        config_file = next(a for a in command if a.startswith("--configfile=")).split("=", 1)[1]
        binds = command[command.index("--apptainer-args") + 1].removeprefix("--bind ").split(",")
        return yaml.safe_load(Path(config_file).read_text()), dict(b.rsplit(":", 1)[::-1] for b in binds)

    return _launch


def workflow_functions(name, config):
    """The Python part of a workflow file (everything before its first rule), run with *config*."""
    original = container_utils.ensure_container
    container_utils.ensure_container = lambda *a, **k: None
    try:
        text = (WORKFLOWS / name).read_text()
        end = min(i for i in (text.find("\nwildcard_constraints:"), text.find("\nif USE_PARCELLATION_SUFFIX:\n")) if i > 0)
        scope = {"config": config}
        exec(compile(text[:end], name, "exec"), scope)
        return scope
    finally:
        container_utils.ensure_container = original


def to_host(path, mounts):
    """Where a path of the container is on the host."""
    for container, host in sorted(mounts.items(), key=lambda m: -len(m[0])):
        if path == container or path.startswith(container + "/"):
            return host + path[len(container):]
    raise AssertionError(f"{path} is not in a mounted folder")


def found(spec, mounts):
    """What metrics_calc.sh finds for ``base:glob:space``: find "$BASE" -path "*$GLOB"."""
    base, pattern = spec.split(":")[:2]
    base = to_host(base, mounts)
    assert Path(base).is_dir(), base
    out = subprocess.run(["find", base, "-path", f"*{pattern}"], capture_output=True, text=True, check=True).stdout
    return sorted(out.split("\n")[:-1])


def job_inputs(config, session):
    """{input: spec} as the job of *session* gets them."""
    wf = workflow_functions("metrics_workflow.smk", config)
    maps = dict(m.split("=", 1) for m in wf["_metrics_spec_str"](session).split(",") if m)
    lesions = dict(m.split("=", 1) for m in (wf["_sif_lesion_path"](session) or "").split(",") if m)
    specs = {"tractography": wf["_sif_tractography_path"](session, "freesurfer"), "t1": wf["_sif_t1_path"](session),
             "dwi": wf["_sif_dwi_path"](session), **maps, **lesions}
    return {k: v for k, v in specs.items() if v}


def metrics_kwargs(form, root):
    """Arguments of run_metrics for one of FORMS below *root*."""
    f = {k: f"{root}/{v}" for k, v in form.items()}
    return dict(tractography_path=f["tractography"], t1_path=f.get("t1"), dwi_path=f.get("dwi"),
                lesion_path=f"wmh={f['wmh']}" if "wmh" in f else None,
                metrics={"dti_fa": f["dti_fa"]} if "dti_fa" in f else None, tract_mode="tractography-atlas")


def run_metrics(**kwargs):
    return metrics_processor.MetricsProcessor().run_metrics(**kwargs)


# ── process-metrics ──────────────────────────────────────────────────────────

@pytest.mark.parametrize("sessions", [SESSIONS, SESSIONS[:1], SESSIONS[2:]], ids=["several", "one", "one, two-level ID"])
@pytest.mark.parametrize("form", FORMS)
def test_every_input_reads_only_its_own_session(results, launch, form, sessions):
    config, mounts = launch(run_metrics, sessions, **metrics_kwargs(FORMS[form], results))
    for session in sessions:
        inputs = job_inputs(config, session)
        assert set(inputs) == {"tractography", "t1", "dwi", "wmh", "dti_fa"}
        for name, spec in inputs.items():
            assert found(spec, mounts) == [str(results / FILES[name].format(s=session))], name


@pytest.mark.parametrize("form", FORMS)
def test_mounted_folders_exist(results, launch, form):
    _, mounts = launch(run_metrics, SESSIONS, **metrics_kwargs(FORMS[form], results))
    for container, host in mounts.items():
        assert "{" not in host
        assert Path(host).is_dir(), f"{container}: {host}"


def test_folder_of_one_session_written_out(results, launch):
    """One session, with its own folder given in full."""
    form = {k: v.replace("{subject}", "sub-1") for k, v in FORMS["{subject} in the folder"].items()}
    config, mounts = launch(run_metrics, ["sub-1"], **metrics_kwargs(form, results))
    for name, spec in job_inputs(config, "sub-1").items():
        assert found(spec, mounts) == [str(results / FILES[name].format(s="sub-1"))], name


@pytest.mark.parametrize("parent", ["study-sub-1-scans", "sub-1"])
def test_session_id_in_the_name_of_a_parent_folder(results, launch, parent):
    """The ID in the path above the results does not make the folder of all sessions the folder of this one."""
    moved = results.parent / parent
    results.rename(moved)
    config, mounts = launch(run_metrics, ["sub-1"], **metrics_kwargs(FORMS["folder of all sessions"], moved))
    for name, spec in job_inputs(config, "sub-1").items():
        assert found(spec, mounts) == [str(moved / FILES[name].format(s="sub-1"))], name


def test_one_folder_for_the_files_of_all_sessions(results, launch):
    """Without session folders the ID in the file name selects the file: sub-1_fa, not old-sub-1_fa or sub-10_fa."""
    flat = results / "flat"
    flat.mkdir()
    for name in ("sub-1", "sub-10", "old-sub-1"):
        (flat / f"{name}_fa.nii.gz").touch()
    form = dict(tractography=FORMS["{subject} in the folder"]["tractography"], dti_fa="flat:{subject}_fa.nii.gz:dwi")
    config, mounts = launch(run_metrics, ["sub-1", "sub-10"], **metrics_kwargs(form, results))
    for session in ("sub-1", "sub-10"):
        assert found(job_inputs(config, session)["dti_fa"], mounts) == [str(flat / f"{session}_fa.nii.gz")]


def test_two_lesion_entries_without_a_name(results, launch):
    """Both are used, as two parts of the lesion set "lesion"."""
    kwargs = metrics_kwargs({"tractography": FORMS["{subject} in the folder"]["tractography"]}, results)
    kwargs["lesion_path"] = f"{results}/bamos:CorrectLesion.nii.gz, {results}/dti/{{subject}}:fa.nii.gz:dwi"
    config, mounts = launch(run_metrics, SESSIONS, **kwargs)
    first, second = workflow_functions("metrics_workflow.smk", config)["_sif_lesion_path"]("sub-1").split(",")
    assert first.startswith("lesion=") and first.endswith(":t1") and second.startswith("lesion=") and second.endswith(":dwi")
    assert found(first.split("=", 1)[1], mounts) == [str(results / FILES["wmh"].format(s="sub-1"))]
    assert found(second.split("=", 1)[1], mounts) == [str(results / FILES["dti_fa"].format(s="sub-1"))]


def test_parcellation_in_the_tractography_path(results, launch):
    form = dict(tractography="tracula/{subject}/tracula-{parcellation}/outputs:dpath/*/path.pd.nii.gz:dwi")
    config, mounts = launch(run_metrics, SESSIONS, **metrics_kwargs(form, results))
    for session in SESSIONS:
        assert found(job_inputs(config, session)["tractography"], mounts) == [str(results / FILES["tractography"].format(s=session))]


@pytest.mark.parametrize("name", ["tractography", "t1", "dwi", "wmh", "dti_fa"])
@pytest.mark.parametrize("form", FORMS)
def test_missing_session_folder_is_an_error(results, launch, form, name):
    top = results / FILES[name].split("/")[0]
    (top / "sub-10").rename(top / "elsewhere")
    with pytest.raises(ValueError, match=r"(?s)folder.*sub-10") as error:
        launch(run_metrics, SESSIONS, **metrics_kwargs(FORMS[form], results))
    assert "sub-02" not in str(error.value)


def test_all_missing_folders_are_reported_together(results, launch):
    for top in ("tracula", "dti"):
        (results / top / "sub-10").rename(results / top / "elsewhere")
    with pytest.raises(ValueError) as error:
        launch(run_metrics, SESSIONS, **metrics_kwargs(FORMS["folder of all sessions"], results))
    assert str(results / "tracula" / "sub-10") in str(error.value) and str(results / "dti" / "sub-10") in str(error.value)


def test_session_folder_linked_from_outside_the_mounts_is_an_error(results, launch, tmp_path):
    """The container would not see the target of the link."""
    folder = results / "dti" / "sub-10"
    folder.rename(tmp_path / "archive")
    folder.symlink_to(tmp_path / "archive")
    with pytest.raises(ValueError, match="link"):
        launch(run_metrics, SESSIONS, **metrics_kwargs(FORMS["folder of all sessions"], results))


@pytest.mark.parametrize("bad", ["dti", "dti/{subject}/dti/outputs", "dti:fa.nii.gz:mni", ":fa.nii.gz", "dti:fa.nii.gz:dwi:x"])
def test_unusable_path_is_an_error(results, launch, bad):
    form = dict(FORMS["{subject} in the folder"])
    kwargs = metrics_kwargs(form, results)
    kwargs["metrics"] = {"dti_fa": bad if bad.startswith(":") else f"{results}/{bad}"}
    with pytest.raises(ValueError, match="dti_fa"):
        launch(run_metrics, SESSIONS, **kwargs)


@pytest.mark.parametrize("form", ["{subject} in the folder", "{subject} in the pattern", "plain path"])
def test_memory_request_reads_the_t1_of_the_session(results, launch, form):
    config, _ = launch(run_metrics, SESSIONS, **metrics_kwargs(FORMS[form], results))
    for session in SESSIONS:
        assert resolve_t1_candidates(config["t1_path"], session) == [str(results / FILES["t1"].format(s=session))]


# ── process-tract-qc ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("path", ["tracula:tracula-freesurfer/outputs/dpath/*/path.pd.trk:dwi",
                                  "tracula/{subject}/tracula-freesurfer/outputs:dpath/*/path.pd.trk:dwi"])
def test_tract_qc_reads_only_its_own_session(results, launch, path):
    from leukoquant.utils.tract_qc_util import find_tract_files

    config, mounts = launch(tract_qc_processor.TractQCProcessor().run_tract_qc, SESSIONS, tractography_path=f"{results}/{path}")
    assert all(Path(host).is_dir() for host in mounts.values())
    wf = workflow_functions("tract_qc_workflow.smk", config)
    for session in SESSIONS:
        expected = [str(results / FILES["trk"].format(s=session))]
        base, rest = wf["_sif_tractography_path"](session).split(":", 1)
        files, names, exists = find_tract_files(session, f"{to_host(base, mounts)}:{rest}", skip_subject_dir=True)
        assert (files, names, exists) == (expected, ["lh.cst"], True)
        assert wf["_resolve_tract_files"](session) == expected  # input of the Snakemake rule


def test_tract_qc_missing_session_folder_is_an_error(results, launch):
    (results / "tracula" / "sub-10").rename(results / "tracula" / "elsewhere")
    with pytest.raises(ValueError, match="sub-10"):
        launch(tract_qc_processor.TractQCProcessor().run_tract_qc, SESSIONS,
               tractography_path=f"{results}/tracula:tracula-freesurfer/outputs/dpath/*/path.pd.trk:dwi")


def test_tract_qc_creates_its_output_folder(results, launch, tmp_path):
    """A folder that does not exist yet is created. The results used to go to its parent folder."""
    out = tmp_path / "new" / "qc"
    config, _ = launch(tract_qc_processor.TractQCProcessor().run_tract_qc, SESSIONS, output_dir=str(out),
                       tractography_path=f"{results}/tracula:tracula-freesurfer/outputs/dpath/*/path.pd.trk:dwi")
    assert config["output_dir"] == str(out.resolve()) and out.is_dir()


# ── process-all ──────────────────────────────────────────────────────────────

def test_process_all_paths_are_unchanged(tmp_path):
    """process-all gives one full path per session. These are the strings its jobs got before the change; no folder has to exist."""
    out = tmp_path / "out"
    binds = {str(out): "/output", str(REPO): "/leukoquant"}
    common = {"leukoquant_parent_dir": str(REPO), "subjects": SESSIONS, "parcellations": ["freesurfer", "gif"],
              "output_dir": str(out), "singularity_binds": binds}
    wf = workflow_functions("metrics_workflow.smk", {
        **common,
        "tractography_path": f"{out}/{{subject}}/tracula-{{parcellation}}/outputs:dpath/*/path.pd.nii.gz:dwi",
        "lesion_path": f"wmh={out}/{{subject}}/bamos/outputs:CorrectLesion.nii.gz:t1",
        "t1_path": None, "dwi_path": None,
        "t1_map": {s: f"/input_t1_{i}/T1.nii.gz" for i, s in enumerate(SESSIONS)},
        "t1_host_map": {s: f"{tmp_path}/{s}/T1.nii.gz" for s in SESSIONS},
        "dwi_map": {s: f"/output/{s}/tracula-freesurfer/outputs/dmri/dwi.nii.gz" for s in SESSIONS},
        "metrics": {"dti_fa": f"{out}/{{subject}}/dti/outputs:fa.nii.gz:dwi", "noddi_odi": f"{out}/{{subject}}/noddi/outputs:odi.nii.gz:dwi"},
        "skip_subject_dir_metrics": False,
        "z_score_map": {s: [f"{out}/{s}/z-score/outputs/dti_fa_z_score.nii.gz"] for s in SESSIONS},
    })
    qc = workflow_functions("tract_qc_workflow.smk", {
        **common, "tractography_path": f"{out}/{{subject}}/tracula-{{parcellation}}/outputs:dpath/*/path.pd.trk:dwi",
        "validate_tractography_glob": False, "use_parcellation_suffix": True,
    })
    for i, s in enumerate(SESSIONS):
        for parc in ("freesurfer", "gif"):
            assert wf["_sif_tractography_path"](s, parc) == f"/output/{s}/tracula-{parc}/outputs:dpath/*/path.pd.nii.gz:dwi"
            assert qc["_sif_tractography_path"](s, parc) == f"/output/{s}/tracula-{parc}/outputs:dpath/*/path.pd.trk:dwi"
        assert wf["_sif_lesion_path"](s) == f"wmh=/output/{s}/bamos/outputs:CorrectLesion.nii.gz:t1"
        assert wf["_sif_t1_path"](s) == f"/input_t1_{i}/T1.nii.gz"
        assert wf["_sif_dwi_path"](s) == f"/output/{s}/tracula-freesurfer/outputs/dmri/dwi.nii.gz"
        assert wf["_metrics_spec_str"](s) == (
            f"dti_fa=/output/{s}/dti/outputs:fa.nii.gz:dwi,noddi_odi=/output/{s}/noddi/outputs:odi.nii.gz:dwi,"
            f"dti_fa_z_score=/output/{s}/z-score/outputs:dti_fa_z_score.nii.gz:dwi")
