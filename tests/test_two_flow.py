"""
Two flows sharing one water surface (``flow_parts="two"``; AW, 2026-12-07;
docs/analysis-two-flow/NOTES.md): the split of the discharge between the channel and
the floodplain is a state of each node, and each reach has an energy row for the
channel and one for the floodplain, each with its own velocity head and friction
slope. The steady flow alone (``solve_flow``).

What each test reads is where the mechanism acts:
- in bank, the floodplain's discharge K_f sigma is zero and the channel's row is the
  divided channel's: the depths are the divided channel's, and the share is zero;
- in normal flow over the banks, the two parts have one friction slope: the share is
  the conveyance split, and the depths are the divided channel's;
- at the Beaver bank-top node, each part's energy level rises with the depth at its
  discharge held (1 - Fr**2 of the part), where the divided section's falls;
- where the banks fall along a reach, the two-flow solve converges where the divided
  one needs the stability floor, and the two differ only near the onset;
- the Jacobian against central differences of the rows.
"""

import os
import sys
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C

from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


def _case(name, dx, floodplain="plain"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return C.solver(C.CASES[name], dx, floodplain)


def _pair(s, fit):
    """The divided channel's depths (no floor) and the two-flow solve's output."""
    a = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    s.flow_parts = "two"
    b = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    s.flow_parts = "divided"
    return a, b


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("name", ["U_Fr0.5", "L_Fr0.5_high", "L_Fr0.5_low"])
def test_in_bank_it_is_the_divided_channel(name, fit):
    s, x = _case(name, 200.0)
    a, b = _pair(s, fit)
    assert np.all(b["floodplain_share"] == 0.0)
    assert np.all(b["discharge_floodplain"] == 0.0)
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


@pytest.mark.parametrize("floodplain", ["plain", "rough_debord"])
def test_normal_flow_over_the_banks_splits_by_conveyance(floodplain):
    s, x = _case("F_uniform_mild", 200.0, floodplain)
    a, b = _pair(s, 10.0 / 3.0)
    H = s.z_f - s.z_t
    assert np.all(b["h"] - H > 0.2)                    # deep over the banks
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(b["h"], H, s.b, s._Qn, s._Bn)
    assert np.max(np.abs(b["floodplain_share"] - K_f / (K_c + K_f))) < 1e-12
    assert np.max(np.abs(b["friction_slope_channel"] - b["friction_slope_floodplain"])) < 1e-15
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


# The Beaver Creek bank-top node (docs/analysis-subsection-criticality/bank_top_energy.py)
B_CH, H_BANK, B_VAL, Q_BEAVER = 15.0, 0.427, 500.0, 5.93


def _beaver_reach():
    x = np.arange(5) * 100.0
    net = build_network([[]], [[]], x=[x], z=[0.00238 * (500.0 - x)], Q=[np.full(5, Q_BEAVER)],
                        B=[np.full(5, B_VAL)], S0=0.00238, x_bl=500.0, z_bl=0.0,
                        water_surface_bl="normal")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net, SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0),
                                     Xi=0.00404, k_w=3.1491e-7, k_n=1e-3, intermittency=0.0502,
                                     flow_parts="two", floodplain_relief=0.0)    # the flat bank top


@pytest.mark.parametrize("y", [0.002, 0.005, 0.01, 0.02])
def test_each_part_rises_with_depth_at_the_beaver_bank_top(y):
    s = _beaver_reach()
    one = lambda v: np.array([float(v)])
    Hp, b, Bv, Q = one(H_BANK), one(B_CH), one(B_VAL), one(Q_BEAVER)
    h = H_BANK + y
    # the split at that depth as the divided channel has it, then held
    g = s._geometry_two(one(h), Hp, b, Bv)
    Qf = float(Q_BEAVER * g["K_f"][0] / (g["K_c"][0] + g["K_f"][0]))
    Qc = Q_BEAVER - Qf

    def levels(hh):
        gg = s._geometry_two(one(hh), Hp, b, Bv)
        p = s._parts_two(one(hh), one(Qf / gg["K_f"][0]), Hp, b, Q, Bv)
        return p["lc"][0], p["lf"][0]
    d = 1e-7
    (cu, fu), (cd, fd) = levels(h + d), levels(h - d)
    dlc, dlf = (cu - cd) / (2 * d), (fu - fd) / (2 * d)
    Fr_c2 = (Qc / (B_CH * h)) ** 2 / (s.g * h)
    Fr_f2 = (Qf / ((B_VAL - B_CH) * y)) ** 2 / (s.g * y)
    assert dlc > 0 and dlf > 0
    assert abs(dlc - (1 - Fr_c2)) < 1e-6 and abs(dlf - (1 - Fr_f2)) < 1e-6
    # the divided section's specific energy, taken as one, falls there
    if y == 0.01:
        E = lambda hh: s._energy_raw(one(hh), Hp, b, Q, Bv)[0]
        assert (E(h + d) - E(h - d)) / (2 * d) < 0


def _beaver_y(flow_parts):
    """The Beaver Y of docs/analysis-two-flow/beaver_y.py (width mode "dynamic", held by
    solve_flow)."""
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs", "analysis-two-flow"))
    try:
        import beaver_y
    finally:
        sys.path.pop(0)
    return beaver_y.build(flow_parts)


@pytest.mark.parametrize("rise", [None, 0.3])
def test_beaver_y_solves_with_the_creek_over_its_banks(rise):
    net, s = _beaver_y("two")
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        o = s.solve_flow(stability_floor=None)
    H = s.z_f - s.z_t
    assert 0.0 < o["h"][9] - H[9] < 0.05               # the creek's last node, just over
    assert 0.0 < o["floodplain_share"][9] < 0.5
    assert o["froude_channel"][9] < 1.0 and o["froude_floodplain"][9] < 1.0
    assert not o["supercritical"].any()


def _falling_banks(Fr=0.7, valley=1000.0):
    mid = 0.5 * C.LENGTH
    case = C.Case("banks_fall_wide", "banks fall from 2 m to 0.3 m over 4 km; valley %g m; "
                  "in-bank Froude %g" % (valley, Fr), ((0.0, C.slope_for_froude(Fr)),), B=valley,
                  H=((0.0, 2.0), (mid - 2000.0, 2.0), (mid + 2000.0, 0.3), (C.LENGTH, 0.3)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return C.solver(case, 10.0)


def test_falling_banks_converge_without_the_floor():
    s, x = _falling_banks()
    with pytest.raises(RuntimeError):                  # the divided channel needs the floor here
        s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    a = s.solve_flow(stability_floor=0.1, friction_fit=None, store=False)
    s.flow_parts = "two"
    b = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    H = s.z_f - s.z_t
    onset = x[np.flatnonzero(b["h"] - H > 0)[0]]
    far = np.abs(x - onset) > 1000.0
    assert np.max(np.abs(b["h"] - a["h"])[far]) < 1e-9
    assert b["froude_channel"].max() < 1.0 and b["froude_floodplain"].max() < 1.0


def _jacobian_pair(s, fit):
    s.flow_parts = "two"
    s._friction_fit, s._outlet_fit = fit, fit is not None
    n = s._n
    k = np.arange(n)
    # (off the bank top, where the channel's wetted perimeter has a kink that
    # central differences straddle)
    h = s.h * (1.0 + 0.05 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + 0.1 * np.cos(k))
    G, J = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b, True)
    J = J.toarray()
    v = np.concatenate([h, sig])
    Jn = np.zeros_like(J)
    for c in range(2 * n):
        d = 1e-6 * abs(v[c]) + 1e-12
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (s._energy_rows_two(s.z_t, s.z_f, vp[:n], vp[n:], s.b)[0]
                    - s._energy_rows_two(s.z_t, s.z_f, vm[:n], vm[n:], s.b)[0]) / (2 * d)
    return J, Jn


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord"),
                                              ("F_uniform_steeper", "debord")])
def test_jacobian_against_differences(name, floodplain, fit):
    s, x = _case(name, 500.0, floodplain)
    J, Jn = _jacobian_pair(s, fit)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_jacobian_against_differences_at_a_junction():
    net, s = _beaver_y("two")
    J, Jn = _jacobian_pair(s, 10.0 / 3.0)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_options_it_is_not_written_for_are_refused():
    s, x = _case("U_Fr0.5", 1000.0)
    s.flow_parts = "two"
    s._friction_weight = 0.6       # the floor per part is written for 1/2 or the fitted weight
    with pytest.raises(ValueError):
        s.solve_flow(friction_fit=None)
    net, _ = _beaver_y("divided")
    kw = dict(Xi=0.00404, k_w=3.1491e-7, k_n=1e-3, resume=True)
    cl = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)
    for bad in (dict(flow_parts="three"),):
        with pytest.raises(ValueError):
            EvolvingChannelSolver(net, cl, flow_parts=bad.pop("flow_parts", "two"), **bad, **kw)


# Stage 2: the coupled bed-flow system of evolve


@pytest.mark.parametrize("rise", [None, 0.3])
def test_coupled_jacobian_against_differences(rise):
    net, s = _beaver_y("two")
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    n, dt = s._n, 3.15576e5
    k = np.arange(n)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * (1.0 + 0.03 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, zf - zt, s.b) * (1.0 + 0.05 * np.cos(k))
    old = (s.z_t, s.z_f, s.b)

    def residual(v):
        s._sig_now = v[3 * n:]
        return s._reduced(v[:n], v[n:2 * n], v[2 * n:3 * n], s.b.copy(), old, dt, False)[0]
    s._sig_now = sig
    _, _, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    assert J.shape == (4 * n, 4 * n)
    J = J.toarray()
    v = np.concatenate([zt, zf, h, sig])
    Jn = np.zeros_like(J)
    for c in range(4 * n):
        d = 1e-6 * max(abs(v[c]), 1e-3)
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (residual(vp) - residual(vm)) / (2 * d)
    assert np.max(np.abs(J - Jn)) < 1e-5 * np.max(np.abs(Jn))


def test_evolve_in_bank_is_the_divided_channel():
    out = {}
    for parts in ("divided", "two"):
        x = np.arange(10) * 100.0
        net = build_network([[]], [[]], x=[x], z=[0.00238 * (1000.0 - x)], Q=[np.full(10, Q_BEAVER)],
                            B=[np.full(10, B_VAL)], S0=0.00238, x_bl=1000.0, z_bl=0.0,
                            water_surface_bl="normal", Q_s_0=1e-4)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(net, SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0), Xi=0.00404,
                                      k_w=3.1491e-7, k_n=1e-3, intermittency=0.0502, flow_parts=parts,
                                      floodplain_relief=0.0)
            s.evolve(2, 3.15576e7)
        assert np.all(s.h < s.z_f - s.z_t)             # in bank
        out[parts] = np.concatenate([s.z_t, s.z_f, s.h, s.b])
    assert np.max(np.abs(out["two"] - out["divided"])) < 1e-9
