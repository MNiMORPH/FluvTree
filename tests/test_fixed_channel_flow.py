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


def solve(name, dx, fade, fit, fade_fit=None):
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
    s._fade_fit = fade_fit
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


@pytest.mark.parametrize("dx", [1000.0, 100.0, 10.0])
def test_the_stability_limit_says_where_the_fading_is_needed(dx):
    # docs/NOTE-velocity-head-fade.md: with the fitted weight and all of the
    # velocity head, a departure of the depth is damped from node to node
    # where Fr^2 < (r / 2) coth(r / 2), r = (10 / 3) L S / h. Read: whether
    # the flow solve without the fading reaches one answer, in the seven
    # uniform cases, against that inequality at normal flow.
    sec = C.gravel_section()
    for name in [n for n in C.CASES if n.startswith("U_")]:
        Fr = float(name[4:])
        h = ((C.Q0 / C.B0) ** 2 / (C.G * Fr * Fr)) ** (1.0 / 3.0)
        r = 10.0 / 3.0 * dx * sec.S(h, C.DEEP, C.B0, C.VALLEY, C.Q0) / h
        damps = Fr * Fr < 0.5 * r / np.tanh(0.5 * r)
        ((ha, oka), (hb, okb)), ref, far = solve(name, dx, None, FIT)
        assert bool(oka and okb and np.max(np.abs(ha - hb)) < 1e-6) is bool(damps), name


@pytest.mark.parametrize("dx", [1000.0, 100.0, 10.0])
def test_the_fading_that_ends_at_the_stability_limit_loses_no_case(dx):
    for name in C.CASES:
        ((ha, oka), (hb, okb)), ref, far = solve(name, dx, FADE, FIT, "limit")
        assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6, name
        if (name, dx) not in KNOWN:
            err = np.abs(ha - ref) / ref
            assert (err[far].max() if far.any() else err.max()) < TOL_FAR[dx], name


FLOOR = ("floor", 0.1)


def _stability_quantity(s, f):
    """n = dE/dh + (psi(r) - 1/2) L s at the depths ``f`` times the solver's
    own, with the solver's specific energy: the step from the node below damps
    a departure of the depth where n > 0 (docs/note-stability-limit)."""
    H = s.z_f - s.z_t
    h = f * s.h
    d = 1e-6 * h
    dE = (s._section(h + d, H, s.b)["E"] - s._section(h - d, H, s.b)["E"]) / (2.0 * d)
    return dE + s._floor_parts(h, np.maximum(H, 0.0), s.b)[1]


def test_the_floor_holds_the_stability_quantity_at_its_margin():
    # Reads the quantity the option acts on. Froude 1.3 on 10-m nodes: without
    # the option n is negative over a range of depths; with it n is the margin
    # there, and the specific energy above that range is untouched.
    s, x = C.solver(C.CASES["U_Fr1.3"], 10.0)
    s._friction_fit = FIT
    factors = (0.5, 0.8, 1.0, 1.1, 1.2, 1.5, 2.5)
    assert min(_stability_quantity(s, f).min() for f in factors) < -0.4
    H = s.z_f - s.z_t
    plain = s._section(1.5 * s.h, H, s.b)["E"]
    s._fade_fit = FLOOR
    assert min(_stability_quantity(s, f).min() for f in factors) > FLOOR[1] - 1e-4
    assert np.allclose(_stability_quantity(s, 1.0), FLOOR[1], atol=1e-4)
    assert np.array_equal(s._section(1.5 * s.h, H, s.b)["E"], plain)


def test_the_floor_leaves_long_cells_alone():
    # on 1,000-m nodes n > 0 at every depth: no node has a depth h*
    s, x = C.solver(C.CASES["U_Fr1.3"], 1000.0)
    s._friction_fit = FIT
    H = np.maximum(s.z_f - s.z_t, 0.0)
    assert not s._floor_depth(H, s.b, FLOOR[1])[0].any()


@pytest.mark.parametrize("dx", [1000.0, 100.0, 10.0])
def test_the_floor_loses_no_case(dx):
    for name in C.CASES:
        ((ha, oka), (hb, okb)), ref, far = solve(name, dx, None, FIT, FLOOR)
        assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6, name
        err = np.abs(ha - ref) / ref
        tol = 0.012 if (name, dx) in KNOWN else TOL_FAR[dx]
        assert (err[far].max() if far.any() else err.max()) < tol, name


def test_the_floor_does_not_touch_a_backwater_below_critical_flow():
    # the case the fading (10, 1) misses: Froude 0.95 on nodes that resolve it
    name, dx = next(iter(KNOWN))
    ((h, _), _), ref, _ = solve(name, dx, None, FIT, FLOOR)
    ((h0, _), _), _, _ = solve(name, dx, None, FIT)
    ((h1, _), _), _, _ = solve(name, dx, FADE, FIT)
    assert np.max(np.abs(h - h0)) < 1e-8               # as with no fading at all
    assert np.max(np.abs(h1 - ref) / ref) > 0.05       # and the fading is off there
