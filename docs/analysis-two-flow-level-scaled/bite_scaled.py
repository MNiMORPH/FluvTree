"""
Bites of the scaled-form tests (tests/test_two_flow_level_scaled.py, the tests named test_scaled_*):
each break below is applied to the code and the tests are run; each break must make some test fail.
  (0) nothing broken
  (1) Debord's factors left out of the scaled shape (_shape_two_scaled)
  (2) the derivative of k_f in the depth set to zero (_shape_two_scaled)
  (3) the floodplain's velocity head left out of the scaled parts (_parts_two_scaled)
  (4) at no discharge, the plain form's parts in place of the scaled limit
Run from the worktree root: PYTHONPATH=src:tests python docs/analysis-two-flow-level-scaled/bite_scaled.py
"""
import sys
import numpy as np
import pytest
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

shape, parts = E._shape_two_scaled, E._parts_two_scaled


def b1(self, *a):
    keep = self.floodplain_interaction
    self.floodplain_interaction = None
    try:
        return shape(self, *a)
    finally:
        self.floodplain_interaction = keep


def b2(self, *a):
    c = shape(self, *a)
    c["dkf"] = 0.0 * c["dkf"]
    return c


def b3(self, h, *a):
    p = parts(self, h, *a)
    p["lf"], p["dlf_dh"], p["dlf_ds"] = h + 0.0, np.ones(np.shape(h)), np.zeros(np.shape(h))
    return p


def b4(self, h, sig, Hp, b, Q, B):
    if np.any(Q == 0):
        self.hydraulics_form = "plain"
        try:
            return self._parts_two(h, sig, Hp, b, Q, B)
        finally:
            self.hydraulics_form = "scaled"
    return parts(self, h, sig, Hp, b, Q, B)


BITES = {0: None, 1: ("_shape_two_scaled", b1), 2: ("_shape_two_scaled", b2),
         3: ("_parts_two_scaled", b3), 4: ("_parts_two_scaled", b4)}


class Plugin:
    def __init__(self, k):
        self.k = k

    def pytest_configure(self, config):
        if BITES[self.k] is not None:
            setattr(E, *BITES[self.k])


for k in BITES:
    print("(%d)" % k, __doc__.split("\n")[3 + k].strip()[4:], flush=True)
    E._shape_two_scaled, E._parts_two_scaled = shape, parts
    pytest.main(["-q", "-p", "no:cacheprovider", "tests/test_two_flow_level_scaled.py", "-k", "scaled",
                 "--no-header", "-rf", "--tb=no"], plugins=[Plugin(k)])
    sys.stdout.flush()
