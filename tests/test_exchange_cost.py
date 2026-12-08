"""
The cost of the lateral exchange in two flows (``exchange_cost="dissipative"``; AW,
2026-12-08: "Lateral motion always costs energy without gaining any";
docs/analysis-exchange-cost/NOTES.md). Over each reach whose ends are states, the
part that receives water from the other pays its deficit of velocity head (no
regain), and the crossing water's lateral route adds bed-friction power, charged to
the parts by discharge.

What each test reads is where the mechanism acts:
- the rows' Jacobian against central differences, at states where each term acts
  (the receiving channel's deficit, the receiving floodplain's, the route), in the
  plain and scaled forms, at a junction, with the floor per part and with the modal
  weights held;
- in bank no water crosses (Q_f = 0): the depths are the divided channel's; in
  uniform flow over the banks no water crosses (dQ = 0): the rows are as without it;
- the circulation of the light Y (the floodplain down, the channel up, phi > 1 at the
  creek's last node) is a root of the rows without the cost and not with it;
- off by default, and refused where it is not written.
"""

import os
import sys
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
import test_two_flow as T

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver, _Fwd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs", "analysis-two-flow"))
import beaver_y as BY                                  # noqa: E402  the Beaver Y
sys.path.pop(0)


def _case(name, dx, floodplain="plain"):
    s, x = T._case(name, dx, floodplain)
    s.flow_parts = "two"
    s.exchange_cost = "dissipative"
    return s, x


def _state(s, a=0.05, c=0.1, ramp=0.0):
    """A state off the solution and off the bank top; ``ramp`` makes sigma grow
    downstream (the floodplain receives, and is faster where it is large)."""
    k = np.arange(s._n)
    h = s.h * (1.0 + a * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + c * np.cos(k)) * (1.0 + ramp * k)
    return h, sig


def _jacobian(s, h, sig):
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


def _acting(s, h, sig):
    """How many reaches each term acts on at (h, sig): the receiving channel's
    deficit, the receiving floodplain's, and the route (on either part)."""
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
    i = s._inn
    if s.junction == "level":
        i = i[~np.isin(i, s._trib_end)]
    dn, w, L = s._down[i], s._q_share[i], s._Ldown[i]
    out = []
    for terms in (("head",), ("route",)):
        saved, s._exchange_terms = s._exchange_terms, terms
        Tc, Tf = s._exchange_two(h, sig, Hp, s.b, s._Qn, s._Bn, p, i, dn, w, L)
        s._exchange_terms = saved
        out += [int(np.sum(Tc.v != 0)), int(np.sum(Tf.v != 0))] if terms == ("head",) else \
            [int(np.sum((Tc.v != 0) | (Tf.v != 0)))]
    return out


def _check(s, h, sig, need=(True, False, True)):
    acts = _acting(s, h, sig)
    for k, want in enumerate(need):
        if want:
            assert acts[k] > 0, acts
    J, Jn = _jacobian(s, h, sig)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


# The Jacobian


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord"),
                                              ("F_uniform_steeper", "debord")])
def test_jacobian_against_differences(name, floodplain, fit):
    s, x = _case(name, 500.0, floodplain)
    s._friction_fit, s._outlet_fit = fit, fit is not None
    _check(s, *_state(s))


@pytest.mark.parametrize("form", ["plain", "scaled"])
def test_jacobian_with_the_floodplain_receiving_and_faster(form):
    s, x = _case("F_backwater", 500.0, "plain")
    s.hydraulics_form = form
    _check(s, *_state(s, ramp=0.4), need=(False, True, True))


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("rise", [None, 0.5])
def test_jacobian_at_a_junction_plain_and_scaled(rise, fit):
    for form in ("plain", "scaled"):
        net, s = T._beaver_y("two")
        if rise is not None:
            net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
        s.exchange_cost, s.hydraulics_form = "dissipative", form
        s._friction_fit, s._outlet_fit = fit, fit is not None
        _check(s, *_state(s, a=0.03, c=0.05), need=(False, False, True))


def test_jacobian_at_a_level_junction():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = BY.build("divided")
        s = BY.E(net, BY.CL, resume=True, flow_parts="two", junction="level", **BY.KW)
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
    s.exchange_cost = "dissipative"
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    _check(s, *_state(s, a=0.03, c=0.05), need=(False, False, True))


def test_jacobian_with_the_modal_weights_held():
    s, x = _case("F_backwater", 500.0, "rough_debord")
    s.depth_weight = "modal"
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    h, sig = _state(s)
    s._Psi_held = s._modal_weights(h, sig, s.z_f - s.z_t, s.b)[2]
    _check(s, h, sig)


def test_jacobian_with_the_floor_per_part():
    s, x = _case("F_break", 1000.0)
    s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, None, False
    s._take_state()
    h, sig = _state(s, a=0.01, c=0.02)
    p = s._parts_two(h, sig, np.maximum(s.z_f - s.z_t, 0.0), s.b, s._Qn, s._Bn, s._floor_two())
    assert p["under_c"].any() or p["under_f"].any()     # the floor acts
    _check(s, h, sig, need=(False, False, True))


# Where no water crosses


@pytest.mark.parametrize("name", ["U_Fr0.5", "L_Fr0.5_high", "L_Fr0.5_low"])
def test_in_bank_it_is_the_divided_channel(name):
    s, x = T._case(name, 200.0)
    a = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    s.flow_parts, s.exchange_cost = "two", "dissipative"
    b = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    assert np.all(b["floodplain_share"] == 0.0)
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


@pytest.mark.parametrize("floodplain", ["plain", "rough_debord"])
def test_uniform_flow_over_the_banks_is_unchanged(floodplain):
    out = []
    for ex in (None, "dissipative"):
        s, x = T._case("F_uniform_mild", 200.0, floodplain)
        s.flow_parts, s.exchange_cost = "two", ex
        out.append(s.solve_flow(stability_floor=None, friction_fit=None, store=False))
    assert out[0]["floodplain_share"].max() > 0.2
    assert np.max(np.abs(out[0]["h"] - out[1]["h"])) < 1e-12


# The circulation at the creek's mouth


def _light_y_level(rise):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = BY.build("divided")
        s = BY.E(net, BY.CL, resume=True, flow_parts="two", junction="level", **BY.KW)
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    return s


def test_the_circulation_at_the_creeks_mouth_is_not_a_root_with_the_cost():
    # the light Y, level junction, +0.75 m, the constant weight: without the cost the
    # rows have a root with the creek's channel flowing up at its last node (phi9 1.298,
    # docs/analysis-exchange-cost/measure.out); with it, that state does not hold the
    # rows, and the solve continued in the cost's strength from it ends with phi <= 1
    s = _light_y_level(0.75)
    o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    assert o["floodplain_share"][9] > 1.2                # the circulation, without the cost
    h, sig = o["h"].copy(), s._sig_trial.copy()
    s.exchange_cost = "dissipative"
    s._friction_fit, s._outlet_fit = None, False
    G = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0]
    assert np.max(np.abs(G)) > 1e-3
    orig = s._exchange_two
    lam = [0.0]
    s._exchange_two = lambda *a: tuple(_Fwd(lam[0] * t.v, lam[0] * t.d) for t in orig(*a))
    done, step = 0.0, 0.05                     # as docs/analysis-exchange-cost/homotopy.py
    for _ in range(40):
        lam[0] = min(1.0, done + step)
        s.h, s._sig = h.copy(), sig.copy()
        try:
            o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
        except RuntimeError:
            step *= 0.5
            continue
        h, sig, done = o["h"].copy(), s._sig_trial.copy(), lam[0]
        if done >= 1.0:
            break
        step *= 1.5
    assert done == 1.0
    wet = s._Qn > 0
    assert o["floodplain_share"][wet].max() <= 1.0
    assert o["discharge_channel"][wet].min() > 0.0
    assert o["water_surface"][9] >= o["water_surface"][10]   # not below the level it drains to


# Defaults and refusals


def test_off_by_default():
    assert EvolvingChannelSolver.exchange_cost is None
    assert EvolvingChannelSolver._exchange_terms == ("head", "route")


def test_options_it_is_not_written_for_are_refused():
    s, x = _case("F_backwater", 500.0)
    s.exchange_cost = "momentum"
    with pytest.raises(ValueError):
        s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    s.exchange_cost = "dissipative"
    s._floodplain_relief = 0.2            # relief is written for (test_exchange_relief.py);
    s._depression_position = 1.5          # a position off [0, 1] is not
    with pytest.raises(ValueError):
        s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    net, s = T._beaver_y("two")
    s.exchange_cost = "dissipative"
    with pytest.raises(ValueError):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.evolve(1, BY.YR)
