"""The compiled programs under external/ are complete, executable and the ones that were tested, and need nothing but the CPU."""
import hashlib
import os
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
EXTERNAL = ROOT / "external"
PROGRAMS = {
    "gif/bin_cpu": ["seg_GIF"],
    "niftyreg/cpu/bin": ["reg_aladin", "reg_f3d", "reg_resample", "reg_transform"],
    "bamos/bin": ["Seg_Analysis", "Seg_BiASM"],
    "niftyseg/bin": ["seg_maths"],
}


@pytest.mark.parametrize("folder", PROGRAMS)
def test_programs_have_the_recorded_checksums(folder):
    """SHA256SUMS is written when the programs are tested, so another program cannot take their place unnoticed."""
    recorded = {name: digest for digest, name in (line.split() for line in (EXTERNAL / folder / "SHA256SUMS").read_text().splitlines())}
    assert set(PROGRAMS[folder]) <= set(recorded)
    for name, digest in recorded.items():
        path = EXTERNAL / folder / name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, name
        assert os.access(path, os.X_OK), name


@pytest.mark.parametrize("folder", PROGRAMS)
def test_programs_need_no_graphics_card_and_name_no_folders(folder):
    for name in PROGRAMS[folder]:
        content = (EXTERNAL / folder / name).read_bytes()
        assert not re.search(rb"libcuda|libcudart|libcusolver|cudaGetErrorString", content), name
        assert not re.search(rb"/(home|SAN|Users)/[a-z]", content), name


def test_scripts_use_only_programs_that_exist():
    """Every /leukoquant/leukoquant/external/... folder of programs that a script names is part of the repository."""
    pattern = re.compile(r"/leukoquant/leukoquant/external/([\w/]+/bin(?:_\w+)?)\b")
    named = {match for path in ROOT.rglob("*") if path.suffix in (".sh", ".py", ".smk") and "source" not in str(path) and "tests" not in path.parts
             for match in pattern.findall(path.read_text())}
    assert {"gif/bin_cpu", "niftyreg/cpu/bin", "bamos/bin", "niftyseg/bin"} <= named
    assert all((EXTERNAL / folder).is_dir() for folder in named), named
