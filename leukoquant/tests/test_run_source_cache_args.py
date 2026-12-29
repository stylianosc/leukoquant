"""Tests for the per-run Snakemake source cache of SGE runs.

With --immediate-submit the launching Snakemake exits as soon as its jobs are
queued. By default it hands those jobs its own temporary source cache folder
and deletes it on exit, so a job starting at that moment crashes with a
FileNotFoundError before it reaches its rule (7 of 150 BaMoS jobs, 2026-12-21).
Every SGE launch must therefore name a cache folder that outlives the launcher.
"""
import re
import tempfile
from pathlib import Path

import pytest

from leukoquant.core.bamos_processor import BaMoSProcessor
from leukoquant.tests.test_bamos_threads import _inputs, _mocks
from leukoquant.utils.snakemake_utils import (
    RUN_CONFIG_DIR, add_run_source_cache_args, write_run_config,
)

CORE = Path(__file__).resolve().parents[1] / "core"
FLAG = "--runtime-source-cache-path"
# Launchers that build a Snakemake command line with --immediate-submit
# (process_all uses Snakemake's Python API and turns cache sharing off instead).
LAUNCHERS = sorted(
    p.name for p in CORE.glob("*_processor.py") if '"--immediate-submit"' in p.read_text()
)


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


def test_folder_sits_next_to_the_run_config_and_is_unique(temp_dir):
    caches = []
    for _ in range(2):
        cfg = write_run_config(temp_dir / "bamos_config.yaml", {"a": 1})
        cmd = ["snakemake"]
        add_run_source_cache_args(cmd, cfg)
        assert cmd[:2] == ["snakemake", FLAG] and len(cmd) == 3
        caches.append(Path(cmd[2]))
    # A new run must never reuse the cached workflow files of an older one.
    assert caches[0] != caches[1]
    assert all(c.is_absolute() and c.parent == temp_dir / RUN_CONFIG_DIR for c in caches)


def test_launchers_found():
    assert len(LAUNCHERS) == 10, LAUNCHERS


@pytest.mark.parametrize("name", LAUNCHERS)
def test_every_sge_launcher_names_a_cache_folder(name):
    text = (CORE / name).read_text()
    # The call belongs to the same `if scheduler == "sge":` block, i.e. it
    # follows the submission options directly.
    assert re.search(
        r'"--immediate-submit".*?\]\)\n\s+add_run_source_cache_args\(snakemake_cmd, config_file\)',
        text, re.S), name
    # Snakemake never read this variable; it only looked like a protection.
    assert "SNAKEMAKE_SOURCECACHE_PATH" not in text


@pytest.mark.parametrize("scheduler,expected", [("sge", 1), ("local", 0)])
def test_bamos_command(temp_dir, scheduler, expected):
    p = _inputs(temp_dir, ["sub-01"])
    m_container, m_run = _mocks()
    with m_container, m_run as run:
        BaMoSProcessor().run_bamos(
            subject_input=p["subjects"], flair_pattern=p["flair"], t1_pattern=p["t1"],
            output_dir=str(temp_dir / "out"), gif_results_pattern=p["gif"], scheduler=scheduler)
    cmd = run.call_args_list[-1].args[0]
    assert cmd.count(FLAG) == expected
    assert cmd[-1] == "all"
