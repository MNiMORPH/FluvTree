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

# A level offered from below under two flows: the channel feels it on its own (its
# specific energy with its discharge held, x_c = 1 - Fr_c**2), the section's discharge
# split as the divided channel splits it at the level's depth. What the tests read:
# - just over the banks of the Beaver section, a level is felt in full by the channel,
#   where the divided section, taken as one, reads it as a control;
# - a water level at base level below the outlet's critical depth is not felt.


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
