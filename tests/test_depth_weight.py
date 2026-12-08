"""
The fitted depth weight in two flows (``depth_weight="modal"`` with ``flow_parts="two"`` and a fitted
friction weight; AW, 2026-12-07; docs/analysis-depth-weight/PROPOSAL.md and BUILD.md).

What each test reads is where the mechanism acts:
- the two modes of the rows linearized at a node (``_modes_two``): their lengths against numpy's
  eigen-decomposition of -M^-1 N at uniform states, the in-bank limit, and the projector's identities.
"""

import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
import test_two_flow as T

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


def _gravel(debord=False):
    """A three-node two-flow reach of the gravel section (channel 100 m, banks 0.5 m, valley 300 m), for
    its section alone."""
    S0 = C.slope_for_froude(0.3)
    x = np.arange(3) * 10.0
    zt = S0 * (30.0 - x)
    nw = build_network([[]], [[]], x=[x], z=[zt + 0.5], Q=[np.full(3, 100.0)], B=[np.full(3, C.VALLEY)],
                       x_bl=30.0, z_bl=0.5, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(3, C.B0))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                  floodplain_interaction="debord" if debord else None,
                                  water_level="normal", flow_parts="two")
    return s, 0.5, C.B0, C.VALLEY, S0


def _beaver():
    """Beaver Creek's section (node 7 of the light Y: sand, channel 15 m, banks 0.43 m, valley 500 m)."""
    net, s = T._beaver_y("two")
    return s, float((s.z_f - s.z_t)[7]), float(s.b[7]), float(s._Bn[7]), 0.00238


SECTIONS = {"gravel": lambda: _gravel(False), "gravel_debord": lambda: _gravel(True), "beaver": _beaver}


def _uniform(s, H, b, Bv, S0, ys):
    """``_parts_two``'s p at uniform flow (sigma = S0**(1/2), Q = (K_c + K_f) S0**(1/2)) at depths ys
    over the bank top (negative: in bank), all nodes at once."""
    h = H + np.asarray(ys, float)
    one = np.ones_like(h)
    g = s._geometry_two(h, H * one, b * one, Bv * one)
    Q = (g["K_c"] + g["K_f"]) * np.sqrt(S0)
    return s._parts_two(h, np.sqrt(S0) * one, H * one, b * one, Q, Bv * one), h, Q, g


@pytest.mark.parametrize("name", list(SECTIONS))
def test_the_lengths_are_the_eigenvalues_of_the_linearized_rows(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    ys = (0.001, 0.003, 0.01, 0.03, 0.1, 1.0)
    p = _uniform(s, H, b, Bv, S0, ys)[0]
    lam_h, lam_s, P = s._modes_two(p)
    for k in range(len(ys)):
        M = np.array([[p["dlc_dh"][k], p["dlc_ds"][k]], [p["dlf_dh"][k], p["dlf_ds"][k]]])
        N = np.array([[p["dSc_dh"][k], p["dSc_ds"][k]], [0.0, p["dSf_ds"][k]]])
        mu = np.linalg.eigvals(-np.linalg.solve(M, N)).real
        assert mu.max() > 0 > mu.min()
        assert abs(lam_h[k] * mu.max() - 1.0) < 1e-10
        assert abs(-lam_s[k] * mu.min() - 1.0) < 1e-10


@pytest.mark.parametrize("name", list(SECTIONS))
def test_in_bank_the_depth_length_is_the_divided_channels_backwater_length(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    ys = (-0.3, -0.1, -0.01, -0.001)
    p, h, Q, g = _uniform(s, H, b, Bv, S0, ys)
    lam_h, lam_s, P = s._modes_two(p)
    Fr2 = (Q / (b * h)) ** 2 / (s.g * h)
    h_K = (5.0 / 3.0) * g["K_c"] / g["dK_c"]
    exact = (1.0 - Fr2) * h_K / ((10.0 / 3.0) * S0)
    assert np.all(np.abs(lam_h / exact - 1.0) < 1e-10)
    assert np.all(lam_s == 0.0)


@pytest.mark.parametrize("name", list(SECTIONS))
def test_the_depth_projector_is_a_projector_onto_the_depth_mode(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    ys = (-0.01, 0.001, 0.003, 0.01, 0.1, 1.0)
    p = _uniform(s, H, b, Bv, S0, ys)[0]
    lam_h, lam_s, P = s._modes_two(p)
    for k in range(len(ys)):
        M = np.array([[p["dlc_dh"][k], p["dlc_ds"][k]], [p["dlf_dh"][k], p["dlf_ds"][k]]])
        N = np.array([[p["dSc_dh"][k], p["dSc_ds"][k]], [0.0, p["dSf_ds"][k]]])
        Pk = P[k]
        scale = np.abs(Pk).max()
        assert np.abs(Pk @ Pk - Pk).max() < 1e-12 * scale
        # the depth mode's slopes are kept, the split mode's removed
        for l, keep in ((lam_h[k], True), (-lam_s[k], False)):
            A = l * N + M
            v = np.linalg.svd(A)[2][-1]
            e = N @ v
            want = e if keep else 0.0 * e
            assert np.abs(Pk @ e - want).max() < 1e-12 * scale * np.abs(e).max()


# ---------------------------------------------------------------------------------------------------
# Step 2: the weights of a reach from a held state, and the rows with them


def _modal(s, fit=10.0 / 3.0):
    s.depth_weight = "modal"
    s._friction_fit = fit
    return s


def _perturbed_y():
    net, s = T._beaver_y("two")
    k = np.arange(s._n)
    h = s.h * (1.0 + 0.05 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + 0.1 * np.cos(k))
    return net, s, h, sig


def test_at_one_half_the_flow_rows_are_the_rows_as_built():
    net, s, h, sig = _perturbed_y()
    G0 = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0]
    _modal(s)
    s._Psi_held = np.broadcast_to(0.5 * np.eye(2), (s._inn.size, 2, 2)).copy()
    G1 = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0]
    assert np.array_equal(G0, G1)
    s._Psi_held = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)[2]
    assert not np.array_equal(G0, s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0])


def test_at_one_half_the_coupled_rows_are_the_rows_as_built():
    net, s, h, sig = _perturbed_y()
    n, dt = s._n, 3.15576e5
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    s._sig_now = sig
    old = (s.z_t, s.z_f, s.b)

    def energy():
        return s._reduced(s.z_t.copy(), s.z_f.copy(), h, s.b.copy(), old, dt, False)[0][2 * n:]
    G0 = energy()
    _modal(s)
    s._Psi_held = np.broadcast_to(0.5 * np.eye(2), (s._inn.size, 2, 2)).copy()
    assert np.array_equal(G0, energy())
    s._Psi_held = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)[2]
    assert not np.array_equal(G0, energy())


def _uniform_reach(name, y, n=6, dx=50.0):
    """A uniform two-flow reach of a section of SECTIONS, normal flow y over the banks."""
    s0, H, b, Bv, S0 = SECTIONS[name]()
    x = np.arange(n) * dx
    zt = S0 * (x[-1] + dx - x)
    one = lambda v: np.array([float(v)])
    g = s0._geometry_two(one(H + y), one(H), one(b), one(Bv))
    Q = float((g["K_c"][0] + g["K_f"][0]) * np.sqrt(S0))
    nw = build_network([[]], [[]], x=[x], z=[zt + H], Q=[np.full(n, Q)], B=[np.full(n, Bv)], x_bl=x[-1] + dx,
                       z_bl=H, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(n, b))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, s0.closure, Xi=0.1, width="fixed", floodplain_relief=0.0, g=s0.g,
                                  floodplain_interaction=s0.floodplain_interaction,
                                  water_level="normal", flow_parts="two")
    h = np.full(n, H + y)
    return s, h, np.full(n, np.sqrt(S0))


@pytest.mark.parametrize("name", list(SECTIONS))
@pytest.mark.parametrize("y", [0.003, 0.03, 0.3])
def test_on_a_uniform_reach_each_mode_takes_its_own_weight(name, y):
    """Where both ends have one state, Psi = (N V) diag(psi_h, 1 - psi_s) (N V)^-1: the depth mode's slopes
    take psi_h on the upper node, the split mode's 1 - psi_s."""
    s, h, sig = _uniform_reach(name, y)
    _modal(s)
    psi_h, psi_s, Psi = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)
    p = s._parts_two(h, sig, s.z_f - s.z_t, s.b, s._Qn, s._Bn)
    lam_h, lam_s, P = s._modes_two(p)
    M = np.array([[p["dlc_dh"][0], p["dlc_ds"][0]], [p["dlf_dh"][0], p["dlf_ds"][0]]])
    N = np.array([[p["dSc_dh"][0], p["dSc_ds"][0]], [0.0, p["dSf_ds"][0]]])
    for l, want in ((lam_h[0], psi_h), (-lam_s[0], 1.0 - psi_s)):
        e = N @ np.linalg.svd(l * N + M)[2][-1]
        for k in range(s._inn.size):
            assert np.abs(Psi[k] @ e - want[k] * e).max() < 1e-12 * np.abs(e).max()
    # and the weights are the fitted psi of the lengths over the cell (the eigenvalue at kappa 10/3)
    from fluvtree.solvers.evolving_channel import _fitted_psi
    assert np.allclose(psi_h, _fitted_psi(lam_h[0] / 50.0)[0], rtol=0, atol=1e-14)
    assert np.allclose(psi_s, _fitted_psi(lam_s[0] / 50.0)[0], rtol=0, atol=1e-14)


# ---------------------------------------------------------------------------------------------------
# Decision 5: the divided channel's fitted length, X / (kappa S), X = (1 - Fr_c**2) h_K in bank
# (``_fit_length = "exact"``; the default since 2026-12-08: docs/analysis-floor-exact/NOTES.md)


@pytest.mark.parametrize("name", list(SECTIONS))
def test_in_bank_the_divided_channels_fitted_length_is_the_depth_modes(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    p, h, Q, g = _uniform(s, H, b, Bv, S0, (-0.3, -0.1, -0.01, -0.001))
    one = np.ones_like(h)
    lam_h = s._modes_two(p)[0]
    s._fit_length = "exact"
    X = s._fit_depth(h, H * one, b * one, Q, Bv * one)[0]
    assert np.all(np.abs(X / ((10.0 / 3.0) * p["S"]) / lam_h - 1.0) < 1e-10)
    # the length as it was, h / (kappa S)
    s._fit_length = "depth"
    assert np.array_equal(s._fit_depth(h, H * one, b * one, Q, Bv * one)[0], h)


@pytest.mark.parametrize("name, dx", [("L_Fr0.95_high", 50.0), ("F_banks_fall", 500.0),
                                      ("F_backwater", 500.0)])
def test_jacobian_of_the_divided_flow_rows_with_the_fitted_length(name, dx):
    s, x = C.solver(C.CASES[name], dx)
    s._friction_fit, s._fit_length = 10.0 / 3.0, "exact"
    n, k = s._n, np.arange(s._n)
    h = s.h * (1.0 + 0.05 * np.sin(k + 0.5))
    J = s._energy_rows(s.z_t, s.z_f, h, s.b, True)[1].toarray()
    Jn = np.zeros_like(J)
    for c in range(n):
        d = 1e-6 * h[c]
        hp, hm = h.copy(), h.copy()
        hp[c] += d
        hm[c] -= d
        Jn[:, c] = (s._energy_rows(s.z_t, s.z_f, hp, s.b)[0] - s._energy_rows(s.z_t, s.z_f, hm, s.b)[0]) / (2 * d)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))



def test_coupled_jacobian_with_the_exact_length():
    import test_mixed_regime_flow as MR
    r = MR.RIVERS["gravel"]
    s = EvolvingChannelSolver(MR.net(r, 1.5), r["c"], Xi=0.1, k_w=MR.k_w_for_widening_time(r, 0.07))
    s._energy_floor, s._friction_fit, s._fit_length = None, MR.FIT, "exact"
    assert MR._jacobian_miss(s) < 2e-5


def test_coupled_jacobian_with_the_exact_length_and_a_level_at_base_level():
    import test_base_level_fields as BL
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = BL._sand_backwater(True)
        s._fit_length = "exact"
        miss, at_outlet = BL._jacobian_miss(s)
    assert miss < 8e-6 and at_outlet < 1e-8


@pytest.mark.parametrize("case", [("sub", "sub", "sub"), ("sup", "sub", "sub"), ("sub", "sub", "sup")])
def test_jacobian_of_the_flow_rows_at_a_level_junction_with_the_exact_length(case):
    import test_junction_level as JL
    s = JL._solver(*case, 1000.0, "level", stability_floor=None, friction_fit=10.0 / 3.0)
    s._friction_fit, s._fit_length = 10.0 / 3.0, "exact"
    n = s._n
    h = s.h * (1.0 + 0.05 * np.random.default_rng(0).standard_normal(n))
    J = s._energy_rows(s.z_t, s.z_f, h, s.b, True)[1].toarray()
    F = np.zeros_like(J)
    for k in range(n):
        e = 1e-6 * h[k]
        hp, hm = h.copy(), h.copy()
        hp[k] += e
        hm[k] -= e
        F[:, k] = (s._energy_rows(s.z_t, s.z_f, hp, s.b)[0] - s._energy_rows(s.z_t, s.z_f, hm, s.b)[0]) / (2 * e)
    assert np.max(np.abs(J - F)) < 1e-5 * np.max(np.abs(J))


@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord")])
def test_jacobian_of_the_two_flow_rows_with_the_exact_length(name, floodplain):
    s, x = T._case(name, 500.0, floodplain)
    s._fit_length = "exact"
    J, Jn = T._jacobian_pair(s, 10.0 / 3.0)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


# ---------------------------------------------------------------------------------------------------
# Step 3: the flow solve with the modal weight, lagged (passes)

import test_split_weight as SW


def _beaver_uniform(y, L, n=60):
    """A uniform reach of Beaver Creek's section (width held), cells L, discharge of normal flow y over
    the banks, the water level at base level 1 mm above the normal water surface (reach_check.py)."""
    s0, H, b, Bv, S0 = _beaver()
    x = np.arange(n) * L
    zt = S0 * (x[-1] + L - x)
    one = lambda v: np.array([float(v)])
    g = s0._geometry_two(one(H + y), one(H), one(b), one(Bv))
    Q = float((g["K_c"][0] + g["K_f"][0]) * np.sqrt(S0))
    nw = build_network([[]], [[]], x=[x], z=[zt + H], Q=[np.full(n, Q)], B=[np.full(n, Bv)], x_bl=x[-1] + L,
                       z_bl=H, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(n, b))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, s0.closure, Xi=0.00404, width="fixed", floodplain_relief=0.0, water_level="normal",
                                  flow_parts="two")
    nw.set_water_surface_bl(float(s.z_t[s._out] + H + y + 0.001))
    return s, H + y, s0


def test_a_depth_departure_over_the_banks_decays_upstream_at_the_depth_modes_rate():
    # Beaver Creek 1 cm over its banks on 20-m cells: lam_h 3.92 m, exp(-L / lam_h) = 0.00608 (the build's
    # h / (kappa S) gives -0.60: a departure that alternates node to node)
    s, hn, s0 = _beaver_uniform(0.01, 20.0)
    s.depth_weight = "modal"
    o = s.solve_flow(stability_floor=None, tol=1e-12, store=False)
    p, _, _, _ = _uniform(s0, float((s.z_f - s.z_t)[0]), float(s.b[0]), float(s._Bn[0]), 0.00238, [0.01])
    exact = np.exp(-20.0 / s0._modes_two(p)[0][0])
    d, k = o["h"] - hn, s._out
    ratios = d[k - 3:k - 1] / d[k - 2:k]                   # the second and third cells above the outlet
    assert abs(exact - 0.00608) < 1e-5
    assert np.all(np.abs(ratios / exact - 1.0) < 0.05)


def test_the_split_does_not_alternate_below_a_step_of_the_valley_with_the_modal_weight():
    # lam_s 5.3 m against cells of 100 m (r 19): the weight 1/2 alternates (trapezoid ratio -0.81); the
    # modal weight takes the departure down by exp(-19) = 5.6e-9 in the first cell, to the solve's
    # tolerance (so only that cell is read)
    s = SW._step_reach(None)
    s.depth_weight = "modal"
    phi = s.solve_flow(stability_floor=None, tol=1e-12, store=False)["floodplain_share"]
    d = phi[20:22] - phi[-1]
    assert abs(d[1] / d[0]) < 1e-2


@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord"),
                                              ("F_uniform_steeper", "debord")])
def test_jacobian_of_the_rows_with_the_weights_held(name, floodplain):
    s, x = T._case(name, 500.0, floodplain)
    s.flow_parts, s.depth_weight = "two", "modal"
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    k = np.arange(s._n)
    h = s.h * (1.0 + 0.05 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + 0.1 * np.cos(k))
    s._Psi_held = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)[2]
    J, Jn = T._jacobian_pair(s, 10.0 / 3.0)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_jacobian_of_the_rows_with_the_weights_held_at_a_junction():
    net, s = T._beaver_y("two")
    s.depth_weight = "modal"
    k = np.arange(s._n)
    h = s.h * (1.0 + 0.05 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + 0.1 * np.cos(k))
    s._friction_fit = 10.0 / 3.0
    s._Psi_held = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)[2]
    J, Jn = T._jacobian_pair(s, 10.0 / 3.0)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


@pytest.mark.parametrize("name", ["L_Fr0.5_high", "L_Fr0.5_low"])
def test_in_bank_it_is_the_divided_channel_with_the_same_length(name):
    # (both solved to 1e-12: two solves along different paths each hold their rows to the tolerance)
    s, x = T._case(name, 100.0)
    s._fit_length = "exact"               # the divided channel given the same length (decision 5)
    a = s.solve_flow(stability_floor=None, tol=1e-12, store=False)
    s.flow_parts, s.depth_weight = "two", "modal"
    b = s.solve_flow(stability_floor=None, tol=1e-12, store=False)
    assert np.all(b["floodplain_share"] == 0.0)
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


def _light_y(rise):
    net, s = T._beaver_y("two")
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    return net, s


@pytest.mark.parametrize("rise", [None, 0.1, 0.5, 1.0])
def test_the_light_y_converges_from_the_solvers_start(rise):
    net, s = _light_y(rise)
    s.depth_weight = "modal"
    o = s.solve_flow(stability_floor=None, store=False)
    assert s.last_modal_passes <= 30
    # the creek's depth over its banks does not alternate node to node at nodes 5-8 (the weight 1/2
    # gives +, -, +, - there: two changes of the sign of its steps); one change is the backwater's
    # dip at +1.0 m (as the divided channel's) and node 8 over its banks at +0.5 m
    over = o["h"] - (s.z_f - s.z_t)
    steps = np.sign(np.diff(over[5:9]))
    assert np.sum(steps[1:] != steps[:-1]) <= 1


@pytest.mark.parametrize("name, dx", [("F_backwater", 200.0), ("F_backwater", 1000.0),
                                      ("F_banks_fall", 200.0), ("F_banks_fall", 1000.0),
                                      ("L_Fr0.5_high", 200.0), ("L_Fr0.5_high", 1000.0)])
def test_the_fixed_cases_converge_from_the_solvers_start(name, dx):
    s, x = T._case(name, dx)
    s.flow_parts, s.depth_weight = "two", "modal"
    s.solve_flow(stability_floor=None, store=False)
    assert s.last_modal_passes <= 30


def test_the_light_y_at_half_a_meter_has_two_solutions_and_returns_the_one_from_its_start():
    """The risk AW noted (2026-12-07): at +0.5 m the discrete rows with the modal weight have two
    solutions, one on each side of node 8's bank top. Pinned: from the solver's own start the solve
    returns node 8 over its banks by 1.05 cm; started from the divided channel's solution, in bank by
    5.1 mm. Both hold the rows at their own weights. The divided start takes the length "exact":
    since "section" became the default (2026-12-08) the divided solution has node 8 over its banks
    (+7.7 mm, against -22.0 mm under "exact"), and from there the solve reaches the same root as
    from the solver's start (+1.045 cm), so that the test would no longer see the second one."""
    H = None
    found = {}
    for start in ("solver", "divided"):
        net, s = _light_y(0.5)
        H = s.z_f - s.z_t
        if start == "divided":
            s.flow_parts, s._fit_length = "divided", "exact"     # an in-bank start (see above)
            s.solve_flow(stability_floor=None)
            s.flow_parts, s._sig = "two", None
        s.depth_weight = "modal"
        o = s.solve_flow(stability_floor=None, store=False)
        s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
        s._Psi_held = s._modal_weights(o["h"], s._sig_trial, H, s.b)[2]
        G = s._energy_rows_two(s.z_t, s.z_f, o["h"], s._sig_trial, s.b)[0]
        assert np.max(np.abs(G)) < 1e-8
        found[start] = o["h"][8] - H[8]
    assert abs(found["solver"] - 1.0455e-2) < 1e-5
    assert abs(found["divided"] + 5.0615e-3) < 1e-5


# ---------------------------------------------------------------------------------------------------
# Step 4: evolve with the modal weight (held through each part)


@pytest.mark.parametrize("rise", [None, 0.3])
def test_coupled_jacobian_with_the_weights_held(rise):
    net, s = T._beaver_y("two")
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    n, dt = s._n, 3.15576e5
    k = np.arange(n)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * (1.0 + 0.03 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, zf - zt, s.b) * (1.0 + 0.05 * np.cos(k))
    s._Psi_held = s._modal_weights(h, sig, zf - zt, s.b)[2]
    old = (s.z_t, s.z_f, s.b)

    def residual(v):
        s._sig_now = v[3 * n:]
        return s._reduced(v[:n], v[n:2 * n], v[2 * n:3 * n], s.b.copy(), old, dt, False)[0]
    s._sig_now = sig
    J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)[2].toarray()
    v = np.concatenate([zt, zf, h, sig])
    Jn = np.zeros_like(J)
    for c in range(4 * n):
        d = 1e-6 * max(abs(v[c]), 1e-3)
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (residual(vp) - residual(vm)) / (2 * d)
    # the energy rows (the bed rows are the build's, with the divided channel's fitted face weight)
    rows = slice(2 * n, 4 * n)
    assert np.max(np.abs(J[rows] - Jn[rows])) < 1e-5 * np.max(np.abs(Jn[rows]))


@pytest.mark.long
def test_the_light_y_evolves_three_years_from_normal_flow():
    # (proposal, trial_evolve.py: 28, 3, 8 parts)
    net, s = T._beaver_y("two")
    s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
    parts = []
    for _ in range(3):
        s.evolve(1, 3.15576e7)
        parts.append(s.last_substeps)
    assert np.all(np.isfinite(s.h)) and np.all(s.h > 0)
    phi = s._sig * s._geometry_two(s.h, np.maximum(s.z_f - s.z_t, 0.0), s.b, s._Bn)["K_f"] / s._Qn
    # the creek's floodplain share does not alternate node to node at nodes 5-8
    steps = np.sign(np.diff(phi[5:9]))
    assert np.sum(steps[1:] != steps[:-1]) <= 1


# ---------------------------------------------------------------------------------------------------
# Step 5 (decision 4): a fitted weight with two flows always carries the split's weight; the mirror is gone


def test_a_fitted_weight_carries_the_splits_weight():
    net, s, h, sig = _perturbed_y()
    s._friction_fit = 10.0 / 3.0
    G0 = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0]
    s.split_weight = "fitted"
    assert np.array_equal(G0, s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0])


@pytest.mark.parametrize("dx", [100.0, 200.0])
def test_the_split_does_not_alternate_on_the_falling_banks_with_the_fitted_weight(dx):
    # F_banks_fall: with the floodplain's weight mirrored the share alternated along the reach (7 and 14
    # sign changes, fixed_cases.out); with the split's weight it does not. Alternation as in
    # fixed_cases.py: interior sign changes of successive differences both larger than 1e-6.
    s, x = T._case("F_banks_fall", dx)
    s.flow_parts = "two"
    phi = s.solve_flow(stability_floor=None, store=False)["floodplain_share"]
    d = np.diff(phi)
    flip = (d[:-1] * d[1:] < 0) & (np.abs(d[:-1]) > 1e-6) & (np.abs(d[1:]) > 1e-6)
    assert not flip.any()


# ---------------------------------------------------------------------------------------------------
# The modal weight with the options merged from feature/dynamic-width (8ad8417): the level junction,
# the scaled form, the floor per part, a floodplain with relief

import test_two_flow_level_scaled as LS


def _held_jacobian(s):
    """The two-flow rows' Jacobian at held modal weights against central differences, at a state off
    the solution and off the bank top."""
    h, sig = LS._state(s)
    s._Psi_held = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)[2]
    J = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b, True)[1].toarray()
    n, v = s._n, np.concatenate([h, sig])
    Jn = np.zeros_like(J)
    for c in range(2 * n):
        d = 1e-6 * abs(v[c]) + 1e-12
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (s._energy_rows_two(s.z_t, s.z_f, vp[:n], vp[n:], s.b)[0]
                    - s._energy_rows_two(s.z_t, s.z_f, vm[:n], vm[n:], s.b)[0]) / (2 * d)
    return np.max(np.abs(J - Jn)) / np.max(np.abs(J))


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("weight", [None, "modal"])
def test_jacobian_at_a_level_junction_with_the_fitted_weight(weight, form):
    # None: the fitted weight carries the split's (decision 4) on the reaches other than each
    # tributary's last; "modal": the modal weight there, the last reach's channel row as built
    s = LS._light_y("level", 0.5)
    s.hydraulics_form, s.depth_weight = form, weight
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    assert _held_jacobian(s) < 1e-6


@pytest.mark.parametrize("rise", [None, 0.5, 1.0])
def test_the_modal_weight_at_a_level_junction_converges(rise):
    s = LS._light_y("level", rise)
    s.depth_weight = "modal"
    o = s.solve_flow(stability_floor=None, store=False)
    assert s.last_modal_passes <= 30 and np.all(np.isfinite(o["h"]))


@pytest.mark.parametrize("rise", [None, 0.5])
def test_the_modal_weight_in_the_scaled_form_is_the_plain_forms(rise):
    out = []
    for form in ("plain", "scaled"):
        net, s = _light_y(rise)
        s.hydraulics_form, s.depth_weight = form, "modal"
        out.append(s.solve_flow(stability_floor=None, tol=1e-12, store=False)["h"])
    assert np.max(np.abs(out[0] - out[1])) < 1e-8


def test_jacobian_with_the_modal_weight_in_the_scaled_form():
    net, s = _light_y(0.3)
    s.hydraulics_form, s.depth_weight = "scaled", "modal"
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    assert _held_jacobian(s) < 1e-6


def test_the_floor_per_part_is_refused_with_the_modal_weight_and_taken_with_either_length():
    # the floor per part takes the corrected length since docs/analysis-floor-exact/NOTES.md
    net, s = _light_y(None)
    s.depth_weight = "modal"
    with pytest.raises(ValueError, match="depth_weight"):
        s.solve_flow(stability_floor=0.1, store=False)
    s.depth_weight = None
    for length in ("exact", "depth"):
        s._fit_length = length
        s.solve_flow(stability_floor=0.1, store=False)      # the floor per part


@pytest.mark.parametrize("relief", [0.05, 0.2])
def test_the_modal_weight_with_a_floodplain_with_relief(relief):
    net, s = _light_y(0.5)
    s._floodplain_relief, s.depth_weight = relief, "modal"
    o = s.solve_flow(stability_floor=None, store=False)
    assert s.last_modal_passes <= 30 and np.all(np.isfinite(o["h"]))
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    assert _held_jacobian(s) < 1e-6
