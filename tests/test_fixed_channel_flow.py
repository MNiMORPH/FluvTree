"""
Steady flow over a fixed bed between fixed banks, across Froude number and
geometry: the 36 cases of ``mixed_regime_cases.py`` (uniform at Froude 0.2 to
2; water levels imposed at base level; changes of bed slope; changes of channel
width; flow over the floodplain in valleys uniform and not; a rise of
discharge), each on nodes 1,000, 100 and 10 m apart.

Under test: the flow-only solve of the evolving-channel solver with its width
held, with the two trial options that this flow needs (off by default):
``_energy_floor = 0.1`` and ``_friction_fit = 10 / 3`` (AW, 2026-12-04:
the floor is the fading of this suite; docs/note-stability-limit).

What each test reads is what the flow solve sets, the depth at every node:
- that Newton's iteration converges from two starting states (the normal
  depths at the local bed slope, and 1.3 times them) to one answer;
- that answer against the reference of ``golden/mixed_regime_reference.npz``
  (the method of HEC-RAS for mixed flow on 2-m nodes; not an outside model):
  the largest relative difference of depth more than 500 m from every place
  where the case changes and from every jump of the reference ("far"; over all
  nodes where none is that far), and the largest over all nodes.

Tolerances (proposed 2026-12-04, from docs/analysis-fixed-channel/
fade_floor_output.txt): far below 0.05, 0.03 and 0.01 on 1,000, 100 and 10 m
(measured: at most 0.0331, 0.0249, 0.0109, the last in the one case of
NEAR_CRITICAL, which has 0.012); over all nodes below 0.65 (a jump is drawn as
a ramp, and the node at a break from a mild to a steep bed has its cell's
normal depth; measured at most 0.4057, 0.4057, 0.5953).
"""

import os
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C

with np.load(os.path.join(os.path.dirname(__file__), "golden", "mixed_regime_reference.npz")) as _f:
    REF = {k: _f[k] for k in _f.files}
FIT = 10.0 / 3.0
TOL_FAR = {1000.0: 0.05, 100.0: 0.03, 10.0: 0.01}
TOL_ALL = 0.65
# A backwater at Froude 0.95 that is two 10-m cells long: off by 0.0109 with
# the floor, which is what it is with no fading at all. The fading (10, 1) had
# taken 60 % of the velocity head there and was off by 0.083
# (docs/analysis-fixed-channel/near_critical_miss_output.txt). With the
# corrected fitted length (``_fit_length = "exact"``, the default since
# 2026-12-08) off by 0.0157, with and without the floor (which does not act
# there): the length is the linearized one, and the backwater from a level 1.5
# normal depths high is a large departure that decays over about 20 m against
# the linearized 1.37 m at normal depth; the miss is at the second and third
# nodes above base level (docs/analysis-floor-exact/outlet_near_critical.out).
NEAR_CRITICAL = {("L_Fr0.95_high", 10.0): 0.016}
FLOOR = 0.1


def solve(name, dx, floor, fit, length=None):
    """Depths from the two starts, whether each converged, the reference at
    the nodes, and the nodes far from every change and jump; ``length``: the
    fitted length (``_fit_length``) where not the default."""
    case = C.CASES[name]
    s, x = C.solver(case, dx)
    if length is not None:
        s._fit_length = length
    ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
    far = np.ones(x.size, bool)
    for xm in list(case.marks) + list(REF["jumps_" + name]):
        far &= np.abs(x - xm) > 500.0
    s._energy_floor, s._friction_fit = floor, fit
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
            yield pytest.param(name, dx, id="%s-%g" % (name, dx))


@pytest.mark.parametrize("name, dx", list(_params()))
def test_flow_converges_to_the_reference(name, dx):
    ((ha, oka), (hb, okb)), ref, far = solve(name, dx, FLOOR, FIT)
    assert oka and okb
    assert np.max(np.abs(ha - hb)) < 1e-6              # one answer from two starts
    err = np.abs(ha - ref) / ref
    assert err.max() < TOL_ALL
    assert (err[far].max() if far.any() else err.max()) < NEAR_CRITICAL.get((name, dx), TOL_FAR[dx])


def test_the_reference_section_is_the_solvers_own():
    assert C.check_section() < 1e-12


def test_the_reference_does_not_hang_on_its_spacing():
    # largest relative difference of depth from the same method on 1-m nodes,
    # more than 100 m from a jump (measured at most 2.2e-3, beside a break)
    assert max(float(REF["refine_" + name]) for name in C.CASES) < 3e-3


@pytest.mark.long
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
    # The inequality is derived for the fitted length h / (kappa S): the test
    # takes that length (``_fit_length = "depth"``). With the corrected length,
    # the default, the condition is Fr^2 < 1 + L s / 2 above critical and none
    # below it (tests/test_floor_exact_length.py).
    sec = C.gravel_section()
    for name in [n for n in C.CASES if n.startswith("U_")]:
        Fr = float(name[4:])
        h = ((C.Q0 / C.B0) ** 2 / (C.G * Fr * Fr)) ** (1.0 / 3.0)
        r = 10.0 / 3.0 * dx * sec.S(h, C.DEEP, C.B0, C.VALLEY, C.Q0) / h
        damps = Fr * Fr < 0.5 * r / np.tanh(0.5 * r)
        ((ha, oka), (hb, okb)), ref, far = solve(name, dx, None, FIT, length="depth")
        assert bool(oka and okb and np.max(np.abs(ha - hb)) < 1e-6) is bool(damps), name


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
    # Reads the quantity the option acts on. Froude 1.3 on 5-m nodes: without
    # the option n is negative over a range of depths; with it n is the margin
    # there, and the specific energy above that range is untouched. (On 10-m
    # nodes, as before 2026-12-08, n is no longer negative at any depth with the
    # corrected fitted length, the default: least n 0.0154 against -0.946 with
    # h / (kappa S); on 5-m nodes -3.68: docs/analysis-floor-exact/n_profiles.out.)
    s, x = C.solver(C.CASES["U_Fr1.3"], 5.0)
    s._friction_fit = FIT
    factors = (0.5, 0.8, 1.0, 1.1, 1.2, 1.5, 2.5)
    assert min(_stability_quantity(s, f).min() for f in factors) < -0.4
    H = s.z_f - s.z_t
    plain = s._section(1.5 * s.h, H, s.b)["E"]
    s._energy_floor = FLOOR
    assert min(_stability_quantity(s, f).min() for f in factors) > FLOOR - 1e-4
    assert np.allclose(_stability_quantity(s, 1.0), FLOOR, atol=1e-4)
    assert np.array_equal(s._section(1.5 * s.h, H, s.b)["E"], plain)


def test_the_floor_leaves_long_cells_alone():
    # on 1,000-m nodes n > 0 at every depth: no node has a depth h*
    s, x = C.solver(C.CASES["U_Fr1.3"], 1000.0)
    s._friction_fit = FIT
    H = np.maximum(s.z_f - s.z_t, 0.0)
    assert not s._floor_table(H, s.b, FLOOR)["unstable"].any()


def test_the_floor_does_not_touch_a_backwater_below_critical_flow():
    # the case that the fading (10, 1), now removed, missed by 0.083: Froude 0.95 on nodes that resolve it
    name, dx = next(iter(NEAR_CRITICAL))
    ((h, _), _), ref, _ = solve(name, dx, FLOOR, FIT)
    ((h0, _), _), _, _ = solve(name, dx, None, FIT)
    assert np.max(np.abs(h - h0)) < 1e-8               # as with no fading at all


# A section with a floodplain can have two ranges of depth with n < mu: below
# the critical depth in bank, and just above the banks. Both are floored; in
# the range between them the energy is lowered by a constant
# (docs/analysis-two-bands; found by a search on 2026-12-04, when the floor
# treated the upper range alone).
HC = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
TWO_STEEP = C.Case("two_steep", "Froude 1.3 in bank, banks 1.5 hc, valley 2000 m",
                   ((0.0, C.slope_for_froude(1.3)),), H=1.5 * HC, B=2000.0)
TWO_MILD = C.Case("two_mild", "Froude 0.9 in bank, banks 1.2 hc, valley 5000 m, level 1.05 hc",
                  ((0.0, C.slope_for_froude(0.9)),), H=1.2 * HC, B=5000.0, level=1.05 * HC)


def _two_starts(case, floor, dx=10.0):
    out = []
    for factor in (1.0, 1.3):
        s, x = C.solver(case, dx)
        s._energy_floor, s._friction_fit, s._outlet_fit = floor, FIT, True
        s.h = factor * s.h
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    return out


# On 5-m nodes since the corrected fitted length became the default (2026-12-08):
# on 10-m nodes its lower range has n > 0 at every depth (least 0.0154) and the
# flow there needs no floor; on 5-m nodes the lower range is 0.146-0.446 m with n
# down to -3.68, the upper 0.708-0.754 m (docs/analysis-floor-exact/n_profiles.out).
DX_TWO = 5.0


def _floor_holds_in_both_ranges(s):
    s._friction_fit = FIT
    H = s.z_f - s.z_t
    depths = np.linspace(0.2, 1.0, 81)                       # m; the ranges: 0.15-0.45, 0.71-0.75
    n_of = lambda: np.array([_stability_quantity(s, d / s.h)[0] for d in depths])
    E_of = lambda d: s._section(np.full(s._n, d), H, s.b)["E"][0]
    raw = n_of()
    in_lower, in_upper = (depths > 0.15) & (depths < 0.44), (depths > 0.715) & (depths < 0.75)
    assert raw[in_lower].max() < FLOOR and raw[in_upper].max() < FLOOR
    plain = [E_of(d) for d in (0.5, 0.6, 0.7, 0.9)]
    s._energy_floor = FLOOR
    assert n_of().min() > FLOOR - 1e-4
    lowered = [a - E_of(d) for a, d in zip(plain, (0.5, 0.6, 0.7, 0.9))]
    # between the ranges: lowered by one constant; above both: untouched
    assert lowered[0] > 1e-3 and max(lowered[:3]) - min(lowered[:3]) < 1e-12 and lowered[3] == 0.0


def test_the_floor_holds_in_both_ranges_of_a_section_with_a_floodplain_on_a_short_reach(monkeypatch):
    # unit-like form of the next test (in the long tier): the quantity is read at
    # the head node alone, of a uniform reach; on a reach of 100 m (20 nodes) in
    # place of 20 km (4,000) it differs by at most 5.2e-7 (1.4e-9 without the
    # floor; energies by 4e-15), against margins of 1e-4 and more
    monkeypatch.setattr(C, "LENGTH", 100.0)
    s, x = C.solver(TWO_STEEP, DX_TWO)
    assert s._n == 20
    _floor_holds_in_both_ranges(s)


@pytest.mark.long
def test_the_floor_holds_in_both_ranges_of_a_section_with_a_floodplain():
    s, x = C.solver(TWO_STEEP, DX_TWO)
    _floor_holds_in_both_ranges(s)


def test_flow_in_the_lower_range_of_two_reaches_one_answer():
    (ha, oka), (hb, okb) = _two_starts(TWO_STEEP, FLOOR, DX_TWO)
    assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6
    # the test bites: without the floor the second start does not converge
    assert not _two_starts(TWO_STEEP, None, DX_TWO)[1][1]


def test_flow_between_the_two_ranges_is_as_without_the_floor():
    # the depths lie where n > mu, under a water level given at base level
    (ha, oka), (hb, okb) = _two_starts(TWO_MILD, FLOOR)
    (h0, ok0), _ = _two_starts(TWO_MILD, None)
    assert oka and okb and ok0 and np.max(np.abs(ha - hb)) < 1e-6
    assert np.max(np.abs(ha - h0)) < 1e-8


# The floodplain's other three forms (AW, 2026-12-04; no relief): a floodplain
# rougher than the channel (Manning's n 0.06 against 0.0303), the Debord
# formula, and both, on the seven cases with flow over the floodplain.
# Reference: golden/floodplain_reference.npz, the same method with each form's
# section. Measured (docs/analysis-fixed-channel/floodplain_forms_output.txt):
# far at most 0.0309, 0.0006, 0.0001 on 1,000, 100, 10 m; over all nodes 0.2564.
TOL_FAR_F = {1000.0: 0.05, 100.0: 0.003, 10.0: 0.001}
with np.load(os.path.join(os.path.dirname(__file__), "golden", "floodplain_reference.npz")) as _f:
    REF_F = {k: _f[k] for k in _f.files}
FORMS = [f for f in C.FLOODPLAINS if f != "plain"]
OVER_BANK = [n for n in C.CASES if n.startswith("F_")]


def solve_floodplain(form, name, dx, reference_form=None):
    """As ``solve``, with the floodplain of ``form``, the floor and the fitted
    weight; the reference is that of ``reference_form`` (default: ``form``)."""
    case = C.CASES[name]
    s, x = C.solver(case, dx, form)
    key = "_%s_%s" % (reference_form or form, name)
    ref = REF_F["depth" + key][np.searchsorted(REF_F["x"], x)]
    far = np.ones(x.size, bool)
    for xm in list(case.marks) + list(REF_F["jumps" + key]):
        far &= np.abs(x - xm) > 500.0
    s._energy_floor, s._friction_fit, s._outlet_fit = FLOOR, FIT, True
    start, out = s.h.copy(), []
    for factor in (1.0, 1.3):
        s.h = factor * start
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    return out, ref, far


@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("name", OVER_BANK)
@pytest.mark.parametrize("dx", [1000.0, 100.0, 10.0])
def test_flow_over_a_rough_floodplain_and_with_debord(form, name, dx):
    ((ha, oka), (hb, okb)), ref, far = solve_floodplain(form, name, dx)
    assert oka and okb
    assert np.max(np.abs(ha - hb)) < 1e-6              # one answer from two starts
    err = np.abs(ha - ref) / ref
    assert err.max() < TOL_ALL
    assert (err[far].max() if far.any() else err.max()) < TOL_FAR_F[dx]


@pytest.mark.parametrize("form", FORMS)
def test_each_floodplain_form_has_its_own_section_and_depths(form):
    assert C.check_section(floodplain=form) < 1e-12
    # the test above bites: the solver with another form's floodplain is far
    # from this form's reference (by more than three times TOL_FAR_F there)
    for other in C.FLOODPLAINS:
        if other != form:
            ((ha, _), _), ref, far = solve_floodplain(other, "F_uniform_mild", 100.0, form)
            assert np.max(np.abs(ha - ref)[far] / ref[far]) > 0.01, other
