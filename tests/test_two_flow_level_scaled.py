"""
Two flows (``flow_parts="two"``) in the scaled form and with the level junction
(docs/analysis-two-flow-level-scaled/NOTES.md).

The scaled form (``hydraulics_form="scaled"``): each part's velocity head and friction
slope written in eta = h / h_ref and the floodplain's share phi = eta**(5/3) k_f sigma,
from the scaled section's shape ratios. What the tests read:
- the parts and the conveyances against the plain form's at the same states (the
  section's arithmetic, where the form acts), to round-off;
- the solved depths and shares against the plain form's;
- the rows' Jacobian against central differences, in the flow alone and in the coupled
  system;
- the limit at no discharge.
"""
import os
import sys
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs", "analysis-two-flow"))
import beaver_y as BY                                  # noqa: E402  the Beaver Y
sys.path.pop(0)


def _case(name, dx, floodplain="plain"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s, x = C.solver(C.CASES[name], dx, floodplain)
    s.flow_parts = "two"
    return s, x


def _beaver_y(rise=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = BY.build("two")
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    return net, s


def _state(s, a=0.05, c=0.1):
    """A state off the solution and off the bank top (where the channel's wetted
    perimeter has a kink that central differences straddle)."""
    k = np.arange(s._n)
    h = s.h * (1.0 + a * np.sin(k + 0.5))
    return h, s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + c * np.cos(k))


def _both_forms(s, f):
    out = []
    for form in ("plain", "scaled"):
        s.hydraulics_form = form
        out.append(f())
    return out


# The scaled form


@pytest.mark.parametrize("relief", [0.0, 0.2])
@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord"),
                                              ("F_uniform_steeper", "debord")])
def test_scaled_parts_are_the_plain_parts(name, floodplain, relief):
    s, x = _case(name, 500.0, floodplain)
    s._floodplain_relief = relief
    h, sig = _state(s)
    H = np.maximum(s.z_f - s.z_t, 0.0)
    for f in (lambda: s._parts_two(h, sig, H, s.b, s._Qn, s._Bn),
              lambda: s._geometry_two(h, H, s.b, s._Bn)):
        p, q = _both_forms(s, f)
        assert set(p) <= set(q)
        for key in p:
            a, b = np.asarray(p[key], float), np.asarray(q[key], float)
            assert np.max(np.abs(a - b)) <= 1e-13 * max(np.max(np.abs(a)), 1e-300), key


def _solve(s, fit):
    return s.solve_flow(stability_floor=None, friction_fit=fit, store=False)


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("case", ["F_backwater", "F_valley_narrows", "beaver_y"])
def test_scaled_solve_is_the_plain_solve(case, fit):
    if case == "beaver_y":
        s = _beaver_y(0.5)[1]
    else:
        s = _case(case, 200.0, "rough_debord")[0]
    a, b = _both_forms(s, lambda: _solve(s, fit))
    assert np.any(a["floodplain_share"] > 0.01)        # over the banks somewhere
    assert np.max(np.abs(a["h"] - b["h"])) < 1e-12
    assert np.max(np.abs(a["floodplain_share"] - b["floodplain_share"])) < 1e-12


def _rows_jacobian(s, h, sig):
    """The flow rows' Jacobian and its central differences."""
    n = s._n
    J = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b, True)[1].toarray()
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
@pytest.mark.parametrize("case", ["F_backwater", "F_backwater_relief", "beaver_y"])
def test_scaled_jacobian_against_differences(case, fit):
    if case == "beaver_y":
        s = _beaver_y(0.3)[1]
    else:
        s = _case("F_backwater", 500.0, "rough_debord")[0]
        s._floodplain_relief = 0.2 if case.endswith("relief") else 0.0
    s.hydraulics_form = "scaled"
    s._friction_fit, s._outlet_fit = fit, fit is not None
    J, Jn = _rows_jacobian(s, *_state(s))
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_scaled_coupled_jacobian_against_differences():
    net, s = _beaver_y(0.3)
    s.hydraulics_form = "scaled"
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    n, dt = s._n, 3.15576e5
    h, sig = _state(s, 0.03, 0.05)
    zt, zf = s.z_t.copy(), s.z_f.copy()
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
    assert np.max(np.abs(J - Jn)) < 1e-5 * np.max(np.abs(Jn))


@pytest.mark.parametrize("Q", [0.0, 1e-12, 1e-6])
def test_scaled_parts_at_no_and_little_discharge(Q):
    # read: one section's parts. With no discharge the channel carries nothing
    # (no velocity head, no friction slope, phi = 0) whatever the depth; with a
    # little, the scaled parts are the plain ones
    s = _beaver_y()[1]
    one = lambda v: np.array([float(v)])
    for h in (0.0, 1e-5, 0.3):
        p, q = _both_forms(s, lambda: s._parts_two(one(h), one(0.01), one(0.2), one(10.0), one(Q),
                                                   one(300.0)))
        assert all(np.all(np.isfinite(q[k])) for k in q)
        if Q == 0.0:
            assert q["Qc"][0] == 0.0 and q["Qf"][0] == 0.0 and q["Sc"][0] == 0.0
            assert q["lc"][0] == h and q["S"][0] == 0.0
        else:
            for k in ("lc", "lf", "Sc", "Sf", "S", "Qc", "Qf"):
                assert abs(p[k][0] - q[k][0]) <= 1e-13 * max(abs(p[k][0]), 1e-300), k


# The level junction (``junction="level"``) and the level at base level under two flows.
# A reach that ends on a level has the channel's row alone, on a section with no state
# (its discharge split as the divided channel splits it at the level's depth), the
# channel feeling the level on its own (its specific energy with its discharge held,
# x_c = 1 - Fr_c**2); the trunk's first node is a head of the split. What the tests read:
# - in bank, the depths of the divided channel's level junction (a single part);
# - over the banks in normal flow, on identical tributaries and a trunk of their sum,
#   the energy junction's depths and shares, and the level rows at its solution;
# - the light Y: the creek's water surface against the creek alone, its base level at
#   the trunk's water surface at the junction (the creek ends as an outlet does);
# - a supercritical tributary into a supercritical trunk: the tributary's row does not
#   depend on the trunk's depth, and holds with the critical depth of its channel;
# - just over the banks of the Beaver section, a level is felt in full by the channel,
#   where the divided section, taken as one, reads it as a control;
# - a water level at base level below the outlet's critical depth is not felt;
# - the Jacobian against central differences.

import test_junction_level as TL                       # noqa: E402  the harness Y
from fluvtree.processes import build_network          # noqa: E402
from fluvtree.closures.gravel import GravelClosure    # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver   # noqa: E402


def _quiet(f, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*a, **k)


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("case", [("sub", "sub", "sub"), ("sup", "sub", "sup"), ("sub", "sub", "sup")])
def test_level_in_bank_is_the_divided_level_junction(case, fit):
    out = []
    for parts in ("divided", "two"):
        s = _quiet(TL._solver, *case, 1000.0, "level")
        s.flow_parts = parts
        out.append(_quiet(s.solve_flow, stability_floor=None, friction_fit=fit, store=False))
    assert np.all(out[1]["floodplain_share"] == 0.0)
    assert np.max(np.abs(out[0]["h"] - out[1]["h"])) < 1e-9


def _overbank_y(dx, junction, bank=0.5):
    """The harness Y with identical tributaries (100 m3/s in 100 m) and a trunk of their
    sum, its banks ``bank`` high: in normal flow, 0.17 m over them everywhere."""
    xs, zts, Qs, bs, S = TL._y("sub", "sub", "sub", dx, (100.0, 100.0), (100.0, 100.0))
    nw = build_network([[], [], [0, 1]], [[2], [2], []], x=[v.copy() for v in xs],
                       z=[zts[k] + bank for k in range(3)],
                       Q=[np.full(xs[k].size, Qs[k]) for k in range(3)],
                       B=[np.full(xs[k].size, 3.0 * bs[k]) for k in range(3)],
                       x_bl=2.0 * TL.LR, z_bl=bank, water_surface_bl="normal", Q_s_0=1.0)
    for k in range(3):
        nw.set_segment_field(k, "b_engineered", np.full(xs[k].size, bs[k]))
        nw.set_segment_field(k, "thalweg", zts[k])
    s = _quiet(EvolvingChannelSolver, nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
               junction=junction, flow_parts="two")
    s.h = s.h * (1.0 + 0.1 * np.sin(np.arange(s._n)))     # a start off the solution
    return s


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("dx", [1000.0, 100.0])
def test_level_on_identical_tributaries_in_normal_flow_is_the_energy_junction(dx, fit):
    out = []
    for junction in ("energy", "level"):
        s = _overbank_y(dx, junction)
        out.append(s.solve_flow(stability_floor=None, friction_fit=fit))
    H = s.z_f - s.z_t
    assert np.all(out[1]["h"] - H > 0.1) and np.all(out[1]["floodplain_share"] > 0.1)
    assert np.max(np.abs(out[0]["h"] - out[1]["h"])) < 1e-10
    assert np.max(np.abs(out[0]["floodplain_share"] - out[1]["floodplain_share"])) < 1e-10
    # the level rule's own rows hold at the energy junction's solution
    e = _overbank_y(dx, "energy")
    e.solve_flow(stability_floor=None, friction_fit=fit)
    s._friction_fit, s._outlet_fit = fit, fit is not None
    G = s._energy_rows_two(s.z_t, s.z_f, e.h, e._sig, s.b)[0]
    assert np.max(np.abs(G)) < 1e-9


def _light_y(junction, rise):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = BY.build("divided")
        s = BY.E(net, BY.CL, resume=True, flow_parts="two", junction=junction, **BY.KW)
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    return s


@pytest.mark.parametrize("rise", [0.1, 0.5, 1.0])
def test_level_the_creek_ends_as_an_outlet_does_on_the_trunk_water_surface(rise):
    # read: the creek's water surface (nodes 5 to 9), against the creek alone with a
    # water level at base level equal to the trunk's water surface at the junction
    # (node 10), base level one reach below node 9 on the trunk's thalweg
    s = _light_y("level", rise)
    o = _quiet(s.solve_flow, stability_floor=None)
    creek, m = slice(5, 10), 10
    assert list(s._trib_end) == [4, 9]
    H9 = float(s.z_f[9] - s.z_t[9])
    net = build_network([[]], [[]], x=[np.arange(5) * BY.DX], z=[s.z_f[creek].copy()],
                        Q=[s._Qn[creek].copy()], B=[s._Bn[creek].copy()], S0=BY.S2,
                        x_bl=5 * BY.DX, z_bl=float(s.z_t[m]) + H9, water_surface_bl="normal")
    for name, v in (("thalweg", s.z_t), ("b", s.b), ("h", o["h"])):
        net.set_segment_field(net.segment_ids[0], name, v[creek].copy())
    alone = _quiet(BY.E, net, BY.CL, resume=True, flow_parts="two",
                   water_level=float(o["water_surface"][m]), **BY.KW)
    a = _quiet(alone.solve_flow, stability_floor=None)
    assert np.max(np.abs(a["water_surface"] - o["water_surface"][creek])) < 1e-8
    assert np.max(np.abs(a["floodplain_share"] - o["floodplain_share"][creek])) < 1e-8


def test_level_the_light_y_converges_and_the_creek_rises_with_the_trunk():
    ws9 = []
    for rise in (None, 0.1, 0.5, 1.0):
        o = _quiet(_light_y("level", rise).solve_flow, stability_floor=None)
        ws9.append(o["water_surface"][9])
    assert np.all(np.diff(ws9) > 0)


def test_level_a_supercritical_tributary_does_not_feel_the_trunk_level():
    # read: tributary 0's row at the junction. Its channel at the trunk's depth there is
    # below its critical depth (u < 1), so the section below is a control at that
    # critical depth: the row does not depend on the trunk's depth, and it holds
    # written out with E = 1.5 h_c and the friction slope at h_c
    s = _quiet(TL._solver, "sup", "sub", "sup", 1000.0, "level")
    s.flow_parts = "two"
    o = _quiet(s.solve_flow, stability_floor=None, friction_fit=None)
    t, m = s._trib_end[0], s._down[s._trib_end[0]]
    hc = ((s._Qn[t] / s.b[t]) ** 2 / s.g) ** (1 / 3.0)
    assert o["froude_channel"][t] > 1.0 and o["h"][m] < hc
    one = lambda v: np.array([float(v)])
    sec = lambda hh: s._section(one(hh), one(s.z_f[t] - s.z_t[t]), s.b[t:t + 1],
                                s._Qn[t:t + 1], s._Bn[t:t + 1])
    a, c = sec(o["h"][t]), sec(hc)
    row = s.z_t[t] + a["E"][0] - s.z_t[m] - 1.5 * hc - s._Ldown[t] * 0.5 * (a["S"][0] + c["S"][0])
    assert abs(row) < 1e-9
    s._friction_fit, s._outlet_fit = None, False
    J = s._energy_rows_two(s.z_t, s.z_f, o["h"], s._sig_trial, s.b, True)[1].toarray()
    assert J[t, m] == 0.0 and J[t, s._n + m] == 0.0


@pytest.mark.parametrize("y", [0.002, 0.01, 0.02])
def test_level_just_over_the_banks_is_felt_by_the_channel(y):
    # read: the section at the lower end of a reach, the Beaver section y over its
    # banks. The channel's x_c > 0 there: it feels the level in full (its terms at the
    # level's depth). At y = 1 cm the divided section, taken as one, reads the level
    # as a control (dE/dh < 0, docs/analysis-subsection-criticality)
    import test_two_flow as T2
    s = T2._beaver_reach()
    one = lambda v: np.array([float(v)])
    Hp, b, Bv, Q = one(T2.H_BANK), one(T2.B_CH), one(T2.B_VAL), one(T2.Q_BEAVER)
    hL = one(T2.H_BANK + y)
    v = s._felt_two(hL, Hp, b, Q, Bv)
    g = s._geometry_two(hL, Hp, b, Bv)
    p = s._parts_two(hL, Q / (g["K_c"] + g["K_f"]), Hp, b, Q, Bv)
    assert v["hv"][0] == hL[0] and v["lc"][0] == p["lc"][0] and v["Sc"][0] == p["Sc"][0]
    if y == 0.01:
        h_s = s._felt(hL, Hp, b, Q, Bv)[0]
        assert h_s[0] - hL[0] > 1e-3


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("delta", [0.0, 0.2])
def test_level_at_base_level_below_critical_is_not_felt(delta, fit):
    # read: the depths of a reach whose water level at base level is below the outlet
    # channel's critical depth: the same at every such level, and the divided
    # channel's (in bank, one part); above it, they rise
    out = {}
    for parts in ("divided", "two"):
        for frac in (0.3, 0.9, 1.3):
            s, x = _case("U_Fr0.5", 100.0)
            s.flow_parts = "divided"
            s.froude_fade_width = delta
            o = s._out
            zt_bl = s.z_bl - max(s.z_f[o] - s.z_t[o], 0.0)
            hc = ((s._Qn[o] / s.b[o]) ** 2 / s.g) ** (1 / 3.0)
            s.network.set_water_surface_bl(float(zt_bl + frac * hc))
            s.flow_parts = parts
            out[(parts, frac)] = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)["h"]
    assert np.max(np.abs(out[("two", 0.3)] - out[("two", 0.9)])) == 0.0
    assert np.max(np.abs(out[("two", 1.3)] - out[("two", 0.3)])) > 1e-2
    for frac in (0.3, 0.9, 1.3):
        assert np.max(np.abs(out[("two", frac)] - out[("divided", frac)])) < 1e-10


def _band_state(s):
    """A state off the solution with tributary 0's channel, at the trunk's depth, just
    below its critical depth (u = h / h_c of its channel's discharge between 0.95 and
    0.99: not felt at delta = 0, inside the band at delta = 0.3)."""
    h, sig = _state(s)
    t, m = s._trib_end[0], s._down[s._trib_end[0]]
    one = lambda v: np.array([float(v)])
    Hp, b, Q, B = (one(v) for v in (max(s.z_f[t] - s.z_t[t], 0.0), s.b[t], s._Qn[t], s._Bn[t]))
    for hm in np.linspace(0.2, 2.0, 1801):
        g = s._geometry_two(one(hm), Hp, b, B)
        Qc = Q[0] * g["K_c"][0] / (g["K_c"][0] + g["K_f"][0])
        u = hm / ((Qc / b[0]) ** 2 / s.g) ** (1 / 3.0)
        if 0.95 < u < 0.99:
            h[m] = hm
            return h, sig
    raise AssertionError("no depth puts the channel below its critical depth")


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("delta", [0.0, 0.3])
@pytest.mark.parametrize("case", ["light_y", "light_y_raised", "harness_band", "overbank_band"])
def test_level_jacobian_against_differences(case, delta, fit, form):
    if case == "harness_band":
        s = _quiet(TL._solver, "sup", "sub", "sup", 1000.0, "level")
        s.flow_parts = "two"
    elif case == "overbank_band":          # the section below over its banks
        s = _overbank_y(1000.0, "level", bank=0.3)
    else:
        s = _light_y("level", 0.5 if case.endswith("raised") else None)
    s.hydraulics_form, s.froude_fade_width = form, delta
    s._friction_fit, s._outlet_fit = fit, fit is not None
    h, sig = _band_state(s) if case.endswith("band") else _state(s)
    if case == "overbank_band":
        t, m = s._trib_end[0], s._down[s._trib_end[0]]
        assert h[m] > s.z_f[t] - s.z_t[t]
    J, Jn = _rows_jacobian(s, h, sig)
    t = s._trib_end
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))
    assert np.max(np.abs(J[t] - Jn[t])) < 1e-6 * np.max(np.abs(J[t]))


def test_level_options_not_written_are_refused():
    # (split_weight="fitted" with the level junction is no longer refused: since
    # the depth-weight build's decision 4 a fitted weight always carries the
    # split's weight, which acts on the reaches other than each tributary's
    # last, whose row is the channel's alone; tests/test_depth_weight.py)
    s = _light_y("level", None)
    with pytest.raises(ValueError):
        _quiet(s.evolve, 1, BY.YR)
