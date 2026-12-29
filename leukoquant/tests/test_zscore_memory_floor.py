"""The z-score memory request has a flat floor so a small reference group cannot starve the non-GLM steps."""
from leukoquant.utils.z_score_utils import _ZSCORE_MEM_FLOOR_MB, compute_zscore_mem_mb


def test_small_reference_group_gets_the_floor():
    # A 30-subject reference group OOM'd at SynthStrip when sized by the GLM term alone.
    assert compute_zscore_mem_mb(0) >= _ZSCORE_MEM_FLOOR_MB
    assert compute_zscore_mem_mb(1) >= _ZSCORE_MEM_FLOOR_MB


def test_request_grows_with_cohort_size_and_stays_capped():
    sizes = [compute_zscore_mem_mb(n) for n in (5, 30, 72, 500)]
    assert sizes == sorted(sizes)
    assert sizes[-1] == 32 * 1024


def test_request_is_a_multiple_of_2g():
    assert all(compute_zscore_mem_mb(n) % 2048 == 0 for n in range(0, 80, 7))
