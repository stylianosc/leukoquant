"""Tests for BaMoS multi-threading (bamos_threads).

The OpenMP build of Seg_BiASM parallelises its EM hot loops over
voxels, giving bit-identical output for any thread count. To use it, the
BaMoS SGE job must reserve as many slots as it runs threads, and the job must
export OMP_NUM_THREADS so OpenMP does not default to every core on the node.

These tests check that:
- `bamos_threads` defaults to 1, so existing runs are unchanged;
- a value from `config_yaml` (or the argument) reaches the Snakemake config;
- invalid values are refused before anything is submitted;
- the SGE parallel environment is chosen correctly (smp for more than one thread).

Snakemake and the container are mocked out, so the tests are fast and hermetic.
"""
import tempfile
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
import yaml

from leukoquant.core.bamos_processor import BaMoSProcessor, apply_bamos
from leukoquant.tests.made_up_scans import write_scan
from leukoquant.utils.snakemake_utils import RUN_CONFIG_DIR
from leukoquant.workflow.bamos_resources import bamos_sge_pe


@pytest.fixture
def temp_dir():
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


def _inputs(temp_dir, subjects):
    """Create made-up T1/FLAIR scans and external GIF result dirs for each subject."""
    patterns = {}
    for modality in ("t1", "flair"):
        d = temp_dir / f"{modality}_input"
        d.mkdir()
        for s in subjects:
            write_scan(d / f"{s}_{modality}.nii.gz")
        patterns[modality] = str(d / ("{subject}_" + modality + ".nii.gz"))
    gif = temp_dir / "gif_results"
    gif.mkdir()
    for s in subjects:
        (gif / s).mkdir()
    patterns["gif"] = str(gif / "{subject}")
    subjects_file = temp_dir / "subjects.txt"
    subjects_file.write_text("\n".join(subjects) + "\n")
    patterns["subjects"] = str(subjects_file)
    return patterns


def _run_config(out_dir):
    """Return the per-run Snakemake config written for this run."""
    runs = sorted((out_dir / RUN_CONFIG_DIR).glob("bamos_config_*.yaml"))
    assert len(runs) == 1, runs
    return yaml.safe_load(runs[0].read_text())


def _mocks():
    """Patch out the container download and the Snakemake subprocess."""
    return (
        patch("leukoquant.core.bamos_processor.ensure_container"),
        patch(
            "leukoquant.core.bamos_processor.subprocess.run",
            return_value=MagicMock(returncode=0, stdout="", stderr=""),
        ),
    )


class TestBamosThreadsConfig:
    def _run_processor(self, temp_dir, **kwargs):
        p = _inputs(temp_dir, ["sub-01"])
        out_dir = temp_dir / "out"
        m_container, m_run = _mocks()
        with m_container, m_run:
            BaMoSProcessor().run_bamos(
                subject_input=p["subjects"], flair_pattern=p["flair"], t1_pattern=p["t1"],
                output_dir=str(out_dir), gif_results_pattern=p["gif"], **kwargs,
            )
        return _run_config(out_dir)

    def test_default_is_one_thread(self, temp_dir):
        assert self._run_processor(temp_dir)["bamos_threads"] == 1

    def test_explicit_threads_reach_snakemake_config(self, temp_dir):
        assert self._run_processor(temp_dir, bamos_threads=4)["bamos_threads"] == 4

    @pytest.mark.parametrize("bad", [0, -2])
    def test_invalid_threads_are_refused(self, temp_dir, bad):
        with pytest.raises(ValueError, match="bamos_threads"):
            self._run_processor(temp_dir, bamos_threads=bad)

    def test_config_yaml_value_is_forwarded(self, temp_dir):
        p = _inputs(temp_dir, ["sub-01"])
        out_dir = temp_dir / "out"
        cfg = temp_dir / "bamos.yaml"
        cfg.write_text(yaml.dump({"bamos_threads": 8}))
        m_container, m_run = _mocks()
        with m_container, m_run:
            result = apply_bamos(
                subject_input=p["subjects"], flair_pattern=p["flair"], t1_pattern=p["t1"],
                output_dir=str(out_dir), gif_results_pattern=p["gif"], config_yaml=str(cfg),
            )
        assert result["success"], result
        assert _run_config(out_dir)["bamos_threads"] == 8


class TestBamosSgePe:
    def test_single_thread_needs_no_pe(self):
        assert bamos_sge_pe(1) is None

    def test_multi_thread_uses_smp(self):
        assert bamos_sge_pe(4) == "smp"
