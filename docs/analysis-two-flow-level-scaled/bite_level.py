"""
Bites of the level tests (tests/test_two_flow_level_scaled.py, the tests named test_level_*): each
break below is applied to the code and the tests are run; each break must make some test fail.
  (0) nothing broken
  (1) the channel's fade off: the level felt in full at every depth (_felt_rectangle)
  (2) the energy junction's rows in place of the level junction's under two flows
  (3) the section below's derivatives in the trunk's depth left out (_felt_two)
  (4) the whole section's fade in place of the channel's (the divided _felt's depth, _felt_two)
  (5) the section below without its floodplain: all of its discharge in the channel (_felt_two)
Run from the worktree root: PYTHONPATH=src:tests python docs/analysis-two-flow-level-scaled/bite_level.py
"""
import sys
import numpy as np
import pytest
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

rect, felt, rows = E._felt_rectangle, E._felt_two, E._energy_rows_two


def b1(u, dl):
    us = np.where(np.isfinite(u), u, 1.0)
    return us + 0.5 / us ** 2, 1.0 - us ** -3.0, us, np.ones(np.shape(u))


def b2(self, *a, **k):
    keep = self.junction
    self.junction = "energy"
    try:
        return rows(self, *a, **k)
    finally:
        self.junction = keep


def b3(self, *a):
    v = felt(self, *a)
    for k in ("lc_h", "Sc_h", "S_h", "hv_h"):
        v[k] = 0.0 * v[k]
    return v


def b4(self, hL, Hp, b, Q, B):
    h_s = self._felt(hL, Hp, b, Q, B)[0]
    return felt(self, h_s, Hp, b, Q, B)


def b5(self, hL, Hp, b, Q, B):
    return felt(self, hL, Hp, b, Q, b * 1.000001)


BITES = {0: None, 1: ("_felt_rectangle", staticmethod(b1)), 2: ("_energy_rows_two", b2),
         3: ("_felt_two", b3), 4: ("_felt_two", b4), 5: ("_felt_two", b5)}


class Plugin:
    def __init__(self, k):
        self.k = k

    def pytest_configure(self, config):
        if BITES[self.k] is not None:
            setattr(E, *BITES[self.k])


for k in BITES:
    print("(%d)" % k, __doc__.split("\n")[3 + k].strip()[4:], flush=True)
    E._felt_rectangle, E._felt_two, E._energy_rows_two = staticmethod(rect), felt, rows
    pytest.main(["-q", "-p", "no:cacheprovider", "tests/test_two_flow_level_scaled.py", "-k", "test_level",
                 "--no-header", "-rf", "--tb=no"], plugins=[Plugin(k)])
    sys.stdout.flush()
