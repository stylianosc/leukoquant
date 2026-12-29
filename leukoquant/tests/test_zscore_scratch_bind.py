"""The standalone process-zscore gives its container a /scratch0.

z_score_workflow.smk makes its working folder in /scratch0, as every other step does. The z-score command was the only one that did not
mount a folder there, so its job stopped with "mkdir: cannot create directory '/scratch0': Read-only file system".
"""
from pathlib import Path
from types import SimpleNamespace

from leukoquant.core import zscore_processor
from leukoquant.tests.made_up_scans import write_scan


def test_scratch_is_mounted(tmp_path, monkeypatch):
    for subject in ("sub-01", "sub-02"):
        for name in ("T1.nii.gz", "fa.nii.gz"):
            write_scan(tmp_path / "data" / subject / name)
    (tmp_path / "healthy.txt").write_text("sub-01\n")
    (tmp_path / "target.txt").write_text("sub-02\n")
    (tmp_path / "demographics.csv").write_text("subject\nsub-01\nsub-02\n")

    commands = []
    monkeypatch.setattr(zscore_processor, "ensure_container", lambda *a, **k: None)
    monkeypatch.setattr(zscore_processor.subprocess, "run",
                        lambda cmd, **k: commands.append(cmd) or SimpleNamespace(returncode=0, stdout="", stderr=""))

    zscore_processor.ZScoreProcessor().run_zscore(
        healthy_subjects_list=str(tmp_path / "healthy.txt"), target_subjects_list=str(tmp_path / "target.txt"),
        demographics_csv=str(tmp_path / "demographics.csv"), t1_pattern=str(tmp_path / "data/{subject}/T1.nii.gz"),
        metrics={"dti_fa": str(tmp_path / "data/{subject}/fa.nii.gz")}, output_dir=str(tmp_path / "out"),
        metric_space="t1")

    command = commands[-1]
    binds = dict(b.rsplit(":", 1)[::-1] for b in command[command.index("--apptainer-args") + 1].removeprefix("--bind ").split(","))
    assert "/scratch0" in binds
    assert Path(binds["/scratch0"]).is_dir()
