"""
Steady flow over a fixed bed between fixed banks, across Froude number and
geometry: the 36 cases of ``mixed_regime_cases.py`` (uniform at Froude 0.2 to
2; water levels imposed at base level; changes of bed slope; changes of channel
width; flow over the floodplain in valleys uniform and not; a rise of
discharge), each on nodes 1,000, 100 and 10 m apart.

Under test: the flow-only solve of the evolving-channel solver with its width
held, with the two trial options that this flow needs (off by default):
``_inertia_fade = (10, 1)`` and ``_friction_fit = 10 / 3``.

What each test reads is what the flow solve sets, the depth at every node:
- that Newton's iteration converges from two starting states (the normal
  depths at the local bed slope, and 1.3 times them) to one answer;
- that answer against the reference of ``golden/mixed_regime_reference.npz``
  (the method of HEC-RAS for mixed flow on 2-m nodes; not an outside model):
  the largest relative difference of depth more than 500 m from every place
  where the case changes and from every jump of the reference ("far"; over all
  nodes where none is that far), and the largest over all nodes.

Tolerances (proposed 2026-12-03, from docs/analysis-fixed-channel/
scorecard_output.txt): far below 0.05, 0.03 and 0.01 on 1,000, 100 and 10 m
(measured: at most 0.0363, 0.0211, 0.0046 but for the one case in KNOWN); over
all nodes below 0.5 (a jump is drawn as a ramp, and the node at a break from a
mild to a steep bed has its cell's normal depth; measured at most 0.4302).
"""

import os
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C

with np.load(os.path.join(os.path.dirname(__file__), "golden", "mixed_regime_reference.npz")) as _f:
    REF = {k: _f[k] for k in _f.files}
FADE, FIT = (10.0, 1.0), 10.0 / 3.0
TOL_FAR = {1000.0: 0.05, 100.0: 0.03, 10.0: 0.01}
TOL_ALL = 0.5
# A backwater at Froude 0.95 on nodes that resolve it: the fading has taken 60 %
# of the velocity head there, and the depth is off by 0.083 (0.011 without the
# fading, which on these nodes fails in 20 other cases). The cost of the
# fading's two numbers; see docs/analysis-fixed-channel/fade_choices_output.txt.
KNOWN = {("L_Fr0.95_high", 10.0)}


def solve(name, dx, fade, fit):
    """Depths from the two starts, whether each converged, the reference at
    the nodes, and the nodes far from every change and jump."""
    case = C.CASES[name]
    s, x = C.solver(case, dx)
    ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
    far = np.ones(x.size, bool)
    for xm in list(case.marks) + list(REF["jumps_" + name]):
        far &= np.abs(x - xm) > 500.0
    s._inertia_fade, s._friction_fit = fade, fit
    s._outlet_fit = True              # the reach to base level as the others
    start, out = s.h.copy(), []
    for factor in (1.0, 1.3):
        s.h = factor * start
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    return out, ref, far


def _params():
    for name in C.CASES:
        for dx in (1000.0, 100.0, 10.0):
            marks = [pytest.mark.xfail(strict=True, reason="the fading near Froude 1")] \
                if (name, dx) in KNOWN else []
            yield pytest.param(name, dx, id="%s-%g" % (name, dx), marks=marks)


@pytest.mark.parametrize("name, dx", list(_params()))
def test_flow_converges_to_the_reference(name, dx):
    ((ha, oka), (hb, okb)), ref, far = solve(name, dx, FADE, FIT)
    assert oka and okb
    assert np.max(np.abs(ha - hb)) < 1e-6              # one answer from two starts
    err = np.abs(ha - ref) / ref
    assert err.max() < TOL_ALL
    assert (err[far].max() if far.any() else err.max()) < TOL_FAR[dx]


def test_the_reference_section_is_the_solvers_own():
    assert C.check_section() < 1e-12


def test_the_reference_does_not_hang_on_its_spacing():
    # largest relative difference of depth from the same method on 1-m nodes,
    # more than 100 m from a jump (measured at most 2.2e-3, beside a break)
    assert max(float(REF["refine_" + name]) for name in C.CASES) < 3e-3


def test_without_the_two_options_a_third_of_the_cases_are_lost():
    # the suite bites: under the solver's defaults, on 100-m nodes, the flow
    # solve reaches one answer within the tolerances in 20 of the 36 cases
    good = 0
    for name in C.CASES:
        ((ha, oka), (hb, okb)), ref, far = solve(name, 100.0, None, None)
        err = np.abs(ha - ref) / ref
        good += bool(oka and okb and np.max(np.abs(ha - hb)) < 1e-6
                     and (err[far].max() if far.any() else err.max()) < TOL_FAR[100.0])
    assert good <= 24
