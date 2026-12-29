"""The commands in the documentation of process-metrics, process-tract-qc and process-zscore run as they are written.

Each command is given to the real command line in a folder that holds the results of the earlier steps where these steps write them.
Only Snakemake, the container and the SGE check are replaced, so a wrong option, a path in a form that the command does not read, or a
pattern that matches no file makes the test fail.
"""
import importlib
import re
import shlex
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from click.testing import CliRunner

from leukoquant.core import metrics_processor, tract_qc_processor, zscore_processor
from leukoquant.tests.made_up_scans import write_scan
from leukoquant.tests.test_session_inputs import found, job_inputs, workflow_functions

cli = importlib.import_module("leukoquant.cli.main")  # the package gives the name "main" to the command group in it
DOCS = Path(__file__).resolve().parents[2] / "docs"
PAGES = ["examples_guide.md", "user_guide.md", "api/process_metrics.md", "api/process_tract_qc.md", "api/process_zscore.md"]
COMMANDS = ("process-metrics", "process-tract-qc", "process-zscore")
SESSIONS = ["sub-001/sub-001-ses-01", "sub-002/sub-002-ses-01"]


def documented_commands():
    for page in PAGES:
        for block in re.findall(r"```bash\n(.*?)```", (DOCS / page).read_text(), re.S):
            for command in re.findall(r"^leukoquant (?:.*\\\n)*.*$", block, re.M):
                args = shlex.split(command.replace("\\\n", " "), comments=True)[1:]
                if args[0] in COMMANDS and "--config-yaml" not in args:
                    yield page, args


def documented_configs():
    """The YAML file that each page of docs/api gives as an example for --config-yaml."""
    for page in [p for p in PAGES if p.startswith("api/")]:
        for block in re.findall(r"```yaml\n(.*?)```", (DOCS / page).read_text(), re.S):
            yield page, block


EXAMPLES = list(documented_commands())
CONFIGS = list(documented_configs())


def write(path, text=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """A working folder with the inputs and results that the examples name, for two sessions."""
    names = {"TRACULA_OUT": "results/tracula", "GIF_OUT": "results/tracula", "BAMOS_OUT": "results/bamos", "DTI_OUT": "results/dti"}
    for session in [*SESSIONS, "sub-01"]:
        for scans in ("examples/sample_files/SCANS", "data", ""):
            write_scan(tmp_path / scans / session / "T1" / "I1.nii.gz")
            write(tmp_path / scans / session / "DWI" / "I2.zip")
        for root in ("results", ""):
            for parcellation in ("freesurfer", "gif"):
                for name in ("path.pd.nii.gz", "path.pd.trk"):
                    write(tmp_path / root / f"tracula/{session}/tracula-{parcellation}/outputs/dpath/lh.cst_avg16_syn_bbr/{name}")
            write(tmp_path / root / f"bamos/{session}/bamos/outputs/CorrectLesion.nii.gz")
            for name in ("fa", "md", "ad", "rd"):
                write(tmp_path / root / f"dti/{session}/dti/outputs/{name}.nii.gz")
    healthy, target = SESSIONS[:1], SESSIONS[1:]
    for lists in ("examples/sample_files/SCANS", "cohorts", "data", "."):
        write(tmp_path / lists / "subjects.txt", "\n".join(SESSIONS))
        write(tmp_path / lists / "target_subjects.txt", "\n".join(target))
        write(tmp_path / lists / "patients.txt", "\n".join(target))
        write(tmp_path / lists / "healthy_subjects.txt", "\n".join(healthy))
        write(tmp_path / lists / "healthy.txt", "\n".join(healthy))
        write(tmp_path / lists / "demographics.csv", "subject,age,sex\n" + "\n".join(f"{s},70,F" for s in SESSIONS))
    (tmp_path / "license").mkdir()

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "check_sge_plugin", lambda *a, **k: None)
    monkeypatch.setattr(metrics_processor, "_resolve_fs_license", lambda *a, **k: tmp_path / "license")
    for module in (metrics_processor, tract_qc_processor, zscore_processor):
        monkeypatch.setattr(module, "ensure_container", lambda *a, **k: None)
    return SimpleNamespace(path=tmp_path, variables=names)


def test_the_pages_have_examples():
    assert {args[0] for _, args in EXAMPLES} == set(COMMANDS)
    assert len(EXAMPLES) >= 10
    assert len(CONFIGS) == 3


@pytest.mark.parametrize("page,args", EXAMPLES, ids=[f"{page}-{args[0]}-{i}" for i, (page, args) in enumerate(EXAMPLES)])
def test_documented_command(folder, monkeypatch, page, args):
    for name, value in folder.variables.items():
        args = [a.replace(f"${name}", value) for a in args]
    args = [a.replace("/data/", f"{folder.path}/") if a.startswith("/data/") or "=/data/" in a else a for a in args]
    run_and_check(monkeypatch, args, [a.split("=", 1)[0] for option, a in zip(args, args[1:]) if option in ("--metric", "-m")])


@pytest.mark.parametrize("page,text", CONFIGS, ids=[page for page, _ in CONFIGS])
def test_documented_config_file(folder, monkeypatch, page, text):
    (folder.path / "config.yaml").write_text(text)
    command = Path(page).stem.replace("_", "-")
    run_and_check(monkeypatch, [command, "--config-yaml", "config.yaml"], list(yaml.safe_load(text).get("metrics", {})))


def run_and_check(monkeypatch, args, maps):
    """Run the command line *args*; every session has to get files, and only its own. *maps*: the maps a z-score run has to use."""
    commands = []
    with monkeypatch.context() as patched:
        patched.setattr(metrics_processor.subprocess, "run",
                        lambda cmd, **k: commands.append(cmd) or SimpleNamespace(returncode=0, stdout="", stderr=""))
        result = CliRunner().invoke(cli.main, args)
    assert result.exit_code == 0, f"{result.output}\n{result.exception!r}"

    command = commands[-1]
    binds = command[command.index("--apptainer-args") + 1].removeprefix("--bind ").split(",")
    mounts = dict(b.rsplit(":", 1)[::-1] for b in binds)
    assert all(Path(host).is_dir() for host in mounts.values())
    config = yaml.safe_load(Path(next(a for a in command if a.startswith("--configfile=")).split("=", 1)[1]).read_text())

    if args[0] == "process-metrics":
        for session in config["subjects"]:
            for name, spec in job_inputs(config, session).items():
                files = found(spec, mounts)
                assert files and all(f"/{session}/" in f for f in files), f"{name}, {session}: {files}"
    elif args[0] == "process-tract-qc":
        workflow = workflow_functions("tract_qc_workflow.smk", config)
        for session in config["subjects"]:
            files = workflow["_resolve_tract_files"](session)
            assert files and all(f"/{session}/" in f and f.endswith(".trk") for f in files)  # QC reads only .trk files
    else:
        assert sorted(config["metrics"]) == sorted(maps)  # a map without files would be dropped
