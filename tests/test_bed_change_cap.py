"""
The cap on a part's bed change (``_bed_cap``, private, off; docs/analysis-bed-change-cap/NOTES.md):
a converged part of the march that changes a node's channel bed by more than the cap (form "depth":
|dz_t| over the depth at the part's start) is taken again, shorter, at the length its own change
says meets the cap; no part is cut below ``_bed_cap_least`` of the step.

What each test reads is where the mechanism acts:
- the measure itself, against the change and depth by hand;
- every accepted part of a step (the state at each ``_finish_step``) under the cap: its bed change
  over its starting depth is within the cap; without the cap, the same step accepts a part that is
  not (so the case exercises it);
- the guard: a cap that no part could meet ends the step in parts no shorter than the least.

Size: the lone bankfull fill of docs/analysis-bed-odd-even (reach.py) on 3 nodes (head, one interior
node, outlet), water level 0.3 m over the outlet's normal surface, one step of 0.005 yr: the
outlet's backwater fills the bed in the first part (with the cap off one part changes the bed by
0.070 of the depth, over a cap of 0.05). Fewer nodes leave no interior node; a shorter step
changes the bed by less than the cap.
"""

import os
import sys
import warnings

import numpy as np
import pytest

YR = 3.15576e7
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs", "analysis-bed-odd-even"))
try:
    import reach as R
finally:
    sys.path.pop(0)

CAP = 0.05
DT = 0.005 * YR


def _fill():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = R.build(n=3, rise=0.3, fit=10.0 / 3.0)
    return s


def _accepted_parts(s):
    """Run one step of DT; return, for each accepted part, |dz_t| / h at the part's start."""
    seen = [(s.z_t.copy(), s.h.copy())]
    finish = s._finish_step

    def finished():
        finish()
        seen.append((s.z_t.copy(), s.h.copy()))
    s._finish_step = finished
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, DT)
    return [np.max(np.abs(z1 - z0) / h0) for (z0, h0), (z1, _) in zip(seen[:-1], seen[1:])]


def test_bed_cap_is_off_by_default():
    s = _fill()
    assert s._bed_cap is None and s.last_bed_cuts == 0


def test_bed_change_measure_is_the_change_over_the_starting_depth():
    s = _fill()
    zt = s.z_t + np.array([0.02, -0.01, 0.003])
    s._bed_cap_form = "depth"
    assert np.allclose(s._bed_change_measure(zt), np.abs(zt - s.z_t) / s.h, rtol=1e-14)
    s._bed_cap_form = "absolute"
    assert np.allclose(s._bed_change_measure(zt), np.abs(zt - s.z_t), rtol=1e-14)
    s._Qn = s._Qn.copy()
    s._Qn[0] = 0.0                                         # no discharge: not asked
    assert s._bed_change_measure(zt)[0] == 0.0


@pytest.mark.parametrize("cap", [None, CAP])
def test_with_the_cap_no_accepted_part_changes_the_bed_by_more_than_it(cap):
    s = _fill()
    s._bed_cap = cap
    s.max_parts = None
    r = _accepted_parts(s)
    if cap is None:
        assert max(r) > CAP                                # the case exercises the cap
    else:
        assert s.last_bed_cuts > 0
        assert max(r) <= CAP * (1.0 + 1e-9)


def test_the_least_part_ends_a_cap_that_no_part_can_meet():
    # a cap of 1e-9 of the depth: every part is cut to the least, 1/8 of the step, and accepted
    s = _fill()
    s._bed_cap, s._bed_cap_least, s.max_parts = 1e-9, 2.0 ** -3, 20
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, DT)
    L = np.array(s.last_substep_lengths)
    assert s.last_substeps == 8 and np.allclose(L, DT / 8, rtol=1e-9)
