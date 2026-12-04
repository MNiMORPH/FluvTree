"""pytest plugin for the bite check: the solvers read Q, B and the heads at
construction only (as before this change), and never again.
    pytest -p without_rereading tests/test_discharge_each_step.py
with this directory on PYTHONPATH."""
from fluvtree.solvers.base import LongProfileSolver

_read = LongProfileSolver._read_reach


def _once(self):
    if self._reach_read is not None:
        return False
    return _read(self)


LongProfileSolver._read_reach = _once
