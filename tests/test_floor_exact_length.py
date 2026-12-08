"""
The stability floor with the corrected fitted length (``_fit_length = "exact"``,
the default from 2026-12-08 until "section" took its place the same day; pinned here; AW's option b of decision 5: the floor derived again
for that length, then the length made the default; docs/analysis-floor-exact/NOTES.md).

With the fitted length lam = X / (kappa S), X = (1 - Fr_c**2) h_K in bank, the
step's stability quantity n = dE/dh + (psi - 1/2) L s, s = -dS/dh, is in bank
    n = (L s / 2) coth(L s / (2 e))   below critical flow (e = dE/dh > 0),
    n = e + L s / 2                   at and above it (X = 0: psi = 1),
continuous at critical flow. Below critical flow n > 0 at any cell length; above
it the step damps a departure where Fr**2 < 1 + L s / 2.

What each test reads is where the mechanism acts:
- n of the solver (``_floor_parts``, the quantity the floor acts on) against that
  closed form, in bank, below and above critical flow;
- whether the flow solve without the floor reaches one answer from two starts on
  uniform reaches, against the condition at normal depth;
- the floor's offset with an anchor below the lowest range of n < mu and one inside
  it: the floored energy is one function of the depth for both (an identity), and
  S_Fr2_to_1.2 on 10-m nodes, whose break sends a departure across that range's
  lower edge, reaches one answer;
- the floor's ranges where n dips under mu just above critical depth: the floored
  n is at least mu there;
- the Jacobian of the divided flow rows with the floor acting under the corrected
  length, plain and scaled, against central differences.
"""

import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
import test_floor_per_part as P

FIT = 10.0 / 3.0
MU = 0.1


@pytest.fixture(autouse=True)
def _exact_length(monkeypatch):
    # the floor derived for "exact" (the default from f18a21b to 2026-12-08, when
    # "section" became the default): every solver of this file takes it. In bank the
    # two are one length; the floor with "section" is tested in
    # test_floor_section_length.py
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    monkeypatch.setattr(EvolvingChannelSolver, "_fit_length", "exact")


def _quiet(f, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*a, **k)


def _closed_n(L_s, e):
    return np.where(e > 0, 0.5 * L_s / np.tanh(0.5 * L_s / np.where(e > 0, e, 1.0)), e + 0.5 * L_s)


def _n_and_closed(s, h, L):
    """n of the solver at the depths ``h`` (every node at one depth) for reaches
    ``L`` long, and the closed form from e and s of the solver's own section."""
    n = s._n
    H = np.full(n, C.DEEP)
    s._Ldown = np.full(n, L)
    hh = np.full(n, h)
    e, fr = s._floor_parts(hh, H, s.b)
    d = 1e-5 * hh
    sl = (s._floor_raw(hh - d, H, s.b)[1] - s._floor_raw(hh + d, H, s.b)[1]) / (2 * d)
    return e[0] + fr[0], float(_closed_n(L * sl[0], e[0]))


@pytest.mark.parametrize("L", [1.0, 10.0, 100.0, 1000.0])
def test_in_bank_n_is_its_closed_form_below_and_above_critical_flow(L):
    s, x = _quiet(C.solver, C.CASES["U_Fr0.5"], 100.0)
    s._friction_fit = FIT
    hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
    worst = 0.0
    for f in np.exp(np.linspace(np.log(0.3), np.log(3.0), 37)):
        n, closed = _n_and_closed(s, f * hc, L)
        worst = max(worst, abs(n - closed) / max(1.0, abs(closed)))
    assert worst < 1e-8                                    # measured 1.7e-10


@pytest.mark.parametrize("name, dx", [("U_Fr1.05", 10.0), ("U_Fr1.3", 10.0), ("U_Fr2", 10.0),
                                      ("U_Fr1.05", 5.0), ("U_Fr1.3", 5.0), ("U_Fr2", 5.0)])
def test_without_the_floor_one_answer_where_the_condition_says(name, dx):
    # 1 + L s / 2 at normal depth: 1.475, 1.881, 4.058 on 10-m nodes against
    # Fr^2 1.1025, 1.69, 4 (damps); 1.24, 1.44, 2.53 on 5-m nodes (U_Fr1.3 and
    # U_Fr2 grow). With h / (kappa S) none of the three is damped on 10-m nodes
    # (docs/analysis-floor-exact/condition.out).
    sec = C.gravel_section()
    Fr = float(name[4:])
    h = ((C.Q0 / C.B0) ** 2 / (C.G * Fr * Fr)) ** (1.0 / 3.0)
    d = 1e-6 * h
    sl = (sec.S(h - d, C.DEEP, C.B0, C.VALLEY, C.Q0) - sec.S(h + d, C.DEEP, C.B0, C.VALLEY, C.Q0)) / (2 * d)
    damps = Fr * Fr < 1.0 + 0.5 * dx * sl
    s, x = _quiet(C.solver, C.CASES[name], dx)
    s._energy_floor, s._friction_fit, s._outlet_fit = None, FIT, True
    start, out = s.h.copy(), []
    for factor in (1.0, 1.3):
        s.h = factor * start
        out.append(_quiet(s._flow_only, tol=1e-9, max_iter=200))
    one = bool(out[0][1] and out[1][1] and np.max(np.abs(out[0][0] - out[1][0])) < 1e-6)
    assert one is bool(damps)


def _anchored_energy(s, h, anchor):
    """The floored specific energy of every node at the depths ``h``, the floor
    anchored at ``anchor``."""
    H = np.maximum(s.z_f - s.z_t, 0.0)
    s._floor_anchor = anchor
    E = s._floor_raw(h, H, s.b)[0]
    return E - s._floor_drop(h, E, H, s.b, MU)[0]


def test_an_anchor_below_the_lowest_range_gives_the_floored_energy_of_one_inside_it():
    # Froude 2 on 10-m nodes: the range of n < mu in bank is 0.287-0.363 m with a
    # band of n > mu below it (docs/analysis-floor-exact/n_profiles.out). Two
    # nodes of one section, anchored on either side of the range's lower edge,
    # have one floored energy at every depth.
    s, x = _quiet(C.solver, C.CASES["U_Fr2"], 10.0)
    s._energy_floor, s._friction_fit = MU, FIT
    H = np.maximum(s.z_f - s.z_t, 0.0)
    t = s._floor_table(H, s.b, MU)
    lo = t["edges"][0][t["unstable"][0]].min()            # the range's top ...
    bottom = t["edges"][0][t["edges"][0] < lo].max()       # ... and its lower edge
    assert 0.28 < bottom < 0.29
    for h in (0.25, 0.28, 0.30, 0.33, 0.40):
        Ea = _anchored_energy(s, np.full(s._n, h), np.full(s._n, bottom + 0.01))   # inside
        Eb = _anchored_energy(s, np.full(s._n, h), np.full(s._n, bottom - 0.01))   # below
        assert abs(Ea[0] - Eb[0]) < 1e-12


def test_a_departure_across_the_lowest_ranges_lower_edge_reaches_one_answer():
    # S_Fr2_to_1.2 on 10-m nodes: the break sends an alternating departure
    # upstream across the lower edge (0.2865 m, normal depth 0.2943 m). With the
    # anchor at its own depth below the range the anchor passes carried a
    # stationary odd-even pattern 12 nodes upstream per pass and did not close in
    # 50 (docs/analysis-floor-exact/NOTES.md).
    s, x = _quiet(C.solver, C.CASES["S_Fr2_to_1.2"], 10.0)
    s._energy_floor, s._friction_fit, s._outlet_fit = MU, FIT, True
    start, out = s.h.copy(), []
    for factor in (1.0, 1.3):
        s.h = factor * start
        out.append(_quiet(s._flow_only, tol=1e-9, max_iter=200))
    assert out[0][1] and out[1][1] and np.max(np.abs(out[0][0] - out[1][0])) < 1e-6


def test_the_floor_holds_n_at_mu_in_the_dip_just_above_critical_depth():
    # In bank, n has a corner at critical depth (L s / 2) and a dip just above
    # it. On reaches 2.5 m long n is 0.1032 at critical depth and under mu from
    # 1.0075 to 1.017 critical depths (least 0.0987), between two depths of the
    # coarse scan (1 and 1.0253): the floor's scan takes more depths there.
    s, x = _quiet(C.solver, C.CASES["U_Fr0.95"], 100.0)
    s._friction_fit, s._energy_floor = FIT, MU
    n = s._n
    H = np.full(n, C.DEEP)
    s._Ldown = np.full(n, 2.5)
    s._floor_key = None
    hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
    depths = hc * np.linspace(1.0, 1.1, 201)
    raw, floored = [], []
    for h in depths:
        hh = np.full(n, h)
        e, fr = s._floor_parts(hh, H, s.b)
        raw.append(e[0] + fr[0])
        d = 1e-6 * hh
        Ep = s._floor_raw(hh + d, H, s.b)[0]
        Em = s._floor_raw(hh - d, H, s.b)[0]
        Dp = s._floor_drop_from_above(hh + d, Ep, H, s.b, MU)[0]
        Dm = s._floor_drop_from_above(hh - d, Em, H, s.b, MU)[0]
        floored.append(((Ep - Dp) - (Em - Dm))[0] / (2 * d[0]) + fr[0])
    raw, floored = np.array(raw), np.array(floored)
    assert raw.min() < MU < raw[0]                         # the dip, under mu
    assert floored.min() > MU - 1e-5


def test_the_floors_offset_where_its_range_spans_the_corner_at_critical_depth():
    # reaches 1 m long: n < mu from below critical depth to 0.483 m, across the
    # corner of n at critical depth (0.467 m). D against scipy's quad with the
    # corner as a break point: within 1e-10 m with the quadrature split there;
    # off by up to 6.1e-05 m with one Gauss rule across it
    # (docs/analysis-floor-exact/kink_quadrature.out)
    from scipy.integrate import quad
    s, x = _quiet(C.solver, C.CASES["U_Fr1.3"], 100.0)
    s._friction_fit, s._energy_floor = FIT, MU
    n = s._n
    H = np.full(n, C.DEEP)
    s._Ldown = np.full(n, 1.0)
    kink = s._floor_kink(H, s.b, s._Qn, s._Bn)[0]
    t = s._floor_table(H, s.b, MU)
    top = t["edges"][0][t["unstable"][0]].max()
    assert 0.25 < kink < top
    n_of = lambda y: float(sum(a[0] for a in s._floor_parts(np.full(n, y), H, s.b)))
    for h in (0.25, 0.35, 0.45):
        hh = np.full(n, h)
        D = s._floor_drop_from_above(hh, s._floor_raw(hh, H, s.b)[0], H, s.b, MU)[0][0]
        ref = quad(lambda y: max(MU - n_of(y), 0.0), h, top, points=[kink], epsabs=1e-13,
                   epsrel=1e-12, limit=200)[0]
        assert abs(D - ref) < 1e-8


def _divided_reach(dx, form):
    s, x = P._reach(dx, 40 * dx, 0.02, 100.0, 100.0, 300.0, 30.0, None)
    s.hydraulics_form = form
    s._energy_floor, s._friction_fit, s._outlet_fit = MU, FIT, True
    return s


@pytest.mark.parametrize("form", ["plain", "scaled"])
def test_jacobian_of_the_divided_rows_with_the_floor_acting(form):
    # a steep in-bank reach (supercritical) on 5-m nodes, perturbed, anchored off
    # the state: the floor acts at most nodes
    s = _divided_reach(5.0, form)
    h, ok = _quiet(s._flow_only, tol=1e-9, max_iter=200)
    assert ok
    k = np.arange(s._n)
    h = h * (1.0 + 0.02 * np.sin(k + 0.5))
    s._floor_anchor = h * (1.0 + 0.03 * np.cos(k))
    H = np.maximum(s.z_f - s.z_t, 0.0)
    under = s._floor_drop(h, s._floor_raw(h, H, s.b)[0], H, s.b, MU)[1]
    assert under.sum() > s._n // 2
    J = s._energy_rows(s.z_t, s.z_f, h, s.b, True)[1].toarray()
    Jn = np.zeros_like(J)
    for c in range(s._n):
        d = 1e-6 * h[c]
        hp, hm = h.copy(), h.copy()
        hp[c] += d
        hm[c] -= d
        Jn[:, c] = (s._energy_rows(s.z_t, s.z_f, hp, s.b)[0] - s._energy_rows(s.z_t, s.z_f, hm, s.b)[0]) / (2 * d)
    # 1e-5: the rows' Jacobian is a forward difference over 1e-7 h of the
    # floored energy; measured 2.4e-6 here (4.9e-7 with h / (kappa S)), the same
    # with central differences over 1e-5, 1e-6 and 1e-7 h in the test: the
    # forward difference less a central one is 1.7e-6 at the worst node, where
    # its truncation is 1e-7 (rounding of the floored energy at that step)
    assert np.max(np.abs(J - Jn)) < 1e-5 * np.max(np.abs(J))
