"""SGE resource helper for the BaMoS workflow (bamos_workflow.smk).

Kept in a plain module, not inline in the Snakefile, so the choice can be
unit-tested (tests/test_bamos_threads.py).
"""
from typing import Optional


def bamos_sge_pe(threads: int) -> Optional[str]:
    """Return the SGE parallel environment for one BaMoS job, or None.

    The SGE executor plugin turns ``threads`` and ``sge_pe`` into
    ``-pe <sge_pe> <threads>`` and divides mem_mb across the slots. So:

    - a multi-threaded job needs ``smp``, so SGE reserves one slot per
      OpenMP thread on a single host instead of oversubscribing the node;
    - a single-threaded job needs no parallel environment.
    """
    return "smp" if threads > 1 else None
