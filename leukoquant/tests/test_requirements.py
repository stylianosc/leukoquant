"""The packages that LeukoQuant itself needs outside its containers are all installed with it.

nibabel was missing from the list. Without it the choice between several diffusion scans of one session (utils/duplicate_dwi.py) and the
memory requests that follow the size of the T1 (utils/metrics_utils.py, utils/z_score_utils.py) were skipped with no more than a warning.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _packages(lines):
    return {line.strip().strip('",').replace("_", "-").lower() for line in lines if "==" in line}


def _pyproject_dependencies():
    text = (ROOT / "pyproject.toml").read_text()
    return _packages(re.search(r"^dependencies = \[\n(.*?)^\]", text, re.S | re.M)[1].splitlines())


def test_both_lists_are_the_same():
    assert _packages((ROOT / "requirements.txt").read_text().splitlines()) == _pyproject_dependencies()


def test_nibabel_is_installed_with_leukoquant():
    assert any(p.startswith("nibabel==") for p in _pyproject_dependencies())
