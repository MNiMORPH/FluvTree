"""Bite of the one-year golden test of tests/test_golden_sobekre.py."""

import numpy as np

from fluvtree.solvers import FiniteVolumeSolver
from patches import wrap

F = "tests/test_golden_sobekre.py::test_bed_at_fixed_width_matches_stored_sobekre_after_a_year[%s]"


def capacity_off(factor):
    """The transport capacity below every node (not the supply at the head) x factor."""
    def make(f):
        def capacity(self, eq, Bv):
            out = f(self, eq, Bv)
            return np.where(self._head, out, factor * out)
        return capacity
    return lambda: wrap(FiniteVolumeSolver, "_capacity_flux", make)


BITES = [
    ("the transport capacity of every section x1.05", capacity_off(1.05),
     [F % c for c in ("case0", "caseA", "caseB")]),
]
