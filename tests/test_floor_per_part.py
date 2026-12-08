"""
The stability floor per part under two flows (``flow_parts="two"`` with a
``stability_floor``; AW, 2026-12-07: "Try splitting the stability floor";
docs/analysis-floor-per-part/NOTES.md). Each part's energy row has a floor of its
own, on that part's stability quantity with its discharge held,

    n_p = dl_p/dh + (w_p - 1/2) L s_p   (dl_p/dh = 1 - Fr_p**2) ,

the channel with its row's weight (fitted or 1/2), the floodplain with 1/2; the
offset D_p moves with the state through the part's discharge, Q_c = Q - K_f sigma,
Q_f = K_f sigma.

What each test reads is where the mechanism acts:
- each part's floored level, at its discharge held, has the slope that makes its
  stability quantity max(n_p, mu): mu where the floor acts, n_p and an untouched
  level (D = 0, or a constant) elsewhere;
- the floodplain's offset at a fixed sigma goes to zero as its depth does: it
  vanishes with K_f at the onset of floodplain flow;
- a reach with a supercritical floodplain sheet and a subcritical channel: two flows
  without the floor fail on 10-m cells; with it they converge, and only the
  floodplain's row is floored;
- in bank the per-part floor is the divided channel's floor: the same depths;
- the Jacobian of the two rows against central differences with the floor acting
  in each part;
- with the fitted weight, the floodplain row's weight is 1/2 under the floor; with
  it mirrored, the floored solve on 10-m cells over the banks does not converge.
"""

import warnings

import numpy as np
import pytest

import mixed_regime_cases as C

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

MU = 0.1
FIT = 10.0 / 3.0


def _case(name, dx):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s, x = C.solver(C.CASES[name], dx)
    s._outlet_fit = True
    return s, x


def _reach(dx, length, S, Q, b, B, H, n_fp, S2=None):
    """A gravel reach with the width held (width mode "fixed"): slope ``S``, and
    ``S2`` below its middle; floodplain Manning's n ``n_fp``; normal flow at base
    level."""
    x = np.arange(0.0, length - 0.5 * dx, dx)
    slope = np.where(x < 0.5 * length, S, S if S2 is None else S2)
    zt = np.cumsum((np.diff(np.append(x, length)) * slope)[::-1])[::-1]
    nw = build_network([[]], [[]], x=[x], z=[zt + H], Q=[np.full(x.size, Q)], B=[np.full(x.size, B)],
                       x_bl=length, z_bl=H, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(x.size, b))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, GravelClosure(D=0.03), Xi=0.1, width="fixed", floodplain_relief=0.0,
                                  floodplain_manning_n=n_fp, water_level="normal")
    s._outlet_fit = True
    return s, x


def _sheet(dx=10.0, length=4000.0):
    """A shallow, smooth, steep floodplain sheet beside a deep, rough channel: banks
    1 m, channel 100 m (gravel), floodplain 200 m at Manning's n 0.012, slope 0.006,
    330 m3/s: at normal flow the channel's Froude number is 0.83 and the
    floodplain's 1.41."""
    return _reach(dx, length, 0.006, 330.0, 100.0, 300.0, 1.0, 0.012)


def _two_starts(s, floor, fit):
    """The flow solve (``_flow_only``) from the start and from 1.3 times it: the
    depths of each and whether each converged."""
    s._energy_floor, s._friction_fit = floor, fit
    start, out = s.h.copy(), []
    for factor in (1.0, 1.3):
        s.h = factor * start
        s._sig = None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    s.h = start
    return out


# Each part's floored stability quantity


def _levels(s, part, Q, h, Hp, b, B, L, fit):
    """A part's level at its discharge ``Q`` held, its floored level, and the
    friction term of its stability quantity, at the depths ``h`` (one node's
    section repeated)."""
    s._friction_fit = fit
    one = np.ones_like(h)
    Qv = Q * one
    if part == "channel":
        l = h + Qv ** 2 / (2.0 * s.g * (b * h) ** 2)
        if fit is None:
            D = s._floor_part_rect(h, Qv, l, b * h, b * one, 0.0, MU)[0]
            fric = np.zeros_like(h)
        else:
            D = s._floor_part_fitted(h, Qv, Hp * one, b * one, B * one, Qv, L * one, MU, None)[0]
            fric = -Qv ** 2 * s._floor_c_channel(h, Hp * one, b * one, B * one, Qv, L * one)[1]
        return l, l - D, fric
    W = B - b
    y = h - Hp
    l = h + Qv ** 2 / (2.0 * s.g * (W * y) ** 2)
    D = s._floor_part_rect(h, Qv, l, W * y, W * one, Hp * one, MU)[0]
    return l, l - D, np.zeros_like(h)


@pytest.mark.parametrize("part, fit", [("channel", None), ("channel", FIT), ("floodplain", None)])
def test_each_parts_floored_quantity_is_mu_where_the_floor_acts_and_n_elsewhere(part, fit):
    s, x = _sheet()
    Hp, b, B, L = 1.0, 100.0, 300.0, 10.0
    if part == "channel":
        Q, h = 330.0, np.exp(np.linspace(np.log(0.3), np.log(3.0), 400))
    else:
        Q, h = 30.0, Hp + np.exp(np.linspace(np.log(0.01), np.log(1.0), 400))
    d = 1e-6 * h
    (lu, fu, _), (ld, fd, _) = (_levels(s, part, Q, h + d, Hp, b, B, L, fit),
                               _levels(s, part, Q, h - d, Hp, b, B, L, fit))
    l, floored, fric = _levels(s, part, Q, h, Hp, b, B, L, fit)
    n = (lu - ld) / (2 * d) + fric                     # the part's own n, at its discharge held
    n_floor = (fu - fd) / (2 * d) + fric               # the same of the floored level
    acts = n < MU
    assert acts.any() and (~acts).any()                # the depths reach on both sides
    assert np.max(np.abs(n_floor - np.maximum(n, MU))) < 1e-5
    # above every range the level is untouched
    top = h[acts].max()
    assert np.all(floored[h > top] == l[h > top])


def test_the_floodplains_floor_vanishes_with_its_conveyance():
    s, x = _sheet()
    s.flow_parts = "two"
    s._energy_floor, s._friction_fit = MU, None
    one = np.ones(1)
    Hp, b, B, Q = 1.0 * one, 100.0 * one, 300.0 * one, 330.0 * one
    sig = np.sqrt(0.006) * one                         # the sheet's sigma, held
    floor = dict(mu=MU, L=10.0 * one, anchor=None)
    ys = np.concatenate([[0.0], np.exp(np.linspace(np.log(1e-8), np.log(0.2), 4000))])
    Df = np.array([s._parts_two(Hp + y, sig, Hp, b, Q, B, floor)["Df"][0] for y in ys])
    on = np.array([s._parts_two(Hp + y, sig, Hp, b, Q, B, floor)["under_f"][0] for y in ys])
    assert Df[0] == 0.0 and not on[0]                  # dry: no floor
    assert on[-1] and Df[-1] > 0.0                     # a sheet 0.2 m deep is floored
    assert np.all(Df[ys < 1e-3] == 0.0)                # shallow, the floor is gone
    assert np.all(np.abs(np.diff(Df)) <= 2.0 * np.diff(ys))    # and it goes continuously


# The supercritical floodplain sheet


@pytest.mark.parametrize("fit", [None, FIT])
def test_a_supercritical_floodplain_sheet_needs_the_floodplains_floor(fit):
    s, x = _sheet()
    s.flow_parts = "two"
    (h0, ok0), (h1, ok1) = _two_starts(s, None, fit)
    assert not (ok0 and ok1 and np.max(np.abs(h0 - h1)) < 1e-6)     # fails without the floor
    (ha, oka), (hb, okb) = _two_starts(s, MU, fit)
    assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6
    s.h = ha
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        o = s.solve_flow(stability_floor=MU, friction_fit=fit, store=False)
    assert np.all(o["froude_floodplain"] > 1.0) and np.all(o["froude_channel"] < 1.0)
    assert o["floored_floodplain"].all() and not o["floored_channel"].any()
    p = s._parts_two(o["h"], s._sig_trial, s.z_f - s.z_t, s.b, s._Qn, s._Bn, s._floor_two())
    assert np.all(p["Dc"] == 0.0)                       # the channel's row is untouched


# In bank the two methods are one


IN_BANK = [("U_Fr1.3", 100.0), ("S_Fr0.45_to_1.28", 100.0), ("S_Fr1.28_to_0.45", 100.0),
           ("S_steep_step", 100.0), ("S_mild_step", 100.0), ("L_Fr1.3_drowned", 100.0),
           ("U_Fr1.3", 10.0), ("S_Fr0.45_to_1.28", 10.0)]


# on 10-m cells with the fit, the long tier (15 s and 6 s under load); the same
# cases on 100-m cells and on 10-m cells without the fit stay in the default
@pytest.mark.parametrize("name, dx, fit", [
    pytest.param(name, dx, fit, marks=[pytest.mark.long] if (dx == 10.0 and fit) else [])
    for name, dx in IN_BANK for fit in (None, FIT)])
def test_in_bank_the_floor_per_part_is_the_divided_channels(name, dx, fit):
    s, x = _case(name, dx)
    (ha, oka), (hb, okb) = _two_starts(s, MU, fit)
    assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6
    s.flow_parts = "two"
    (ta, tka), (tb, tkb) = _two_starts(s, MU, fit)
    assert tka and tkb
    assert np.all(ta < s.z_f - s.z_t)                  # in bank
    assert np.max(np.abs(ta - ha)) < 1e-8 and np.max(np.abs(tb - ha)) < 1e-8


# The Jacobian with the floor acting in each part


def _jacobian_pair(s, fit, seed):
    """The two rows' Jacobian and its central differences, at the solved state of
    ``s`` perturbed, with the anchor perturbed; and how many nodes each part's
    floor acts on there."""
    s.flow_parts = "two"
    s._energy_floor, s._friction_fit = MU, fit
    s._take_state()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h, ok = s._flow_only(tol=1e-9, max_iter=200)
    assert ok
    rng = np.random.default_rng(seed)
    h = h * (1.0 + 0.01 * rng.standard_normal(h.size))
    sig = s._sig_trial * (1.0 + 0.01 * rng.standard_normal(h.size))
    s._floor_anchor = h * (1.0 + 0.05 * rng.standard_normal(h.size))
    zt, zf, b = s.z_t, s.z_f, s.b
    G, J = s._energy_rows_two(zt, zf, h, sig, b, True)
    p = s._parts_two(h, sig, np.maximum(zf - zt, 0.0), b, s._Qn, s._Bn, s._floor_two())
    n = h.size
    J = J.toarray()
    Jn = np.zeros_like(J)
    v = np.concatenate([h, sig])
    for c in range(2 * n):
        d = 1e-6 * abs(v[c])
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (s._energy_rows_two(zt, zf, vp[:n], vp[n:], b)[0]
                    - s._energy_rows_two(zt, zf, vm[:n], vm[n:], b)[0]) / (2 * d)
    return J, Jn, int(p["under_c"].sum()), int(p["under_f"].sum())


@pytest.mark.parametrize("which", ["break_1000", "steep_in_bank_5_fit", "sheet_10_fit"])
def test_jacobian_with_the_floor_acting_against_differences(which):
    if which == "break_1000":                          # both parts floored, the weight 1/2
        s, x = _case("F_break", 1000.0)
        fit = None
    elif which == "steep_in_bank_5_fit":               # the channel's fitted floor
        # 5-m cells: on 10-m cells, with the corrected fitted length (the
        # default since 2026-12-08), the floor no longer acts on this reach
        s, x = _reach(5.0, 200.0, 0.02, 100.0, 100.0, 300.0, 30.0, None)
        fit = FIT
    else:                                              # the floodplain's floor, fitted channel row
        s, x = _sheet(10.0, 400.0)
        fit = FIT
    J, Jn, uc, uf = _jacobian_pair(s, fit, 3)
    if which != "sheet_10_fit":
        assert uc > 0
    if which != "steep_in_bank_5_fit":
        assert uf > 0
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


# The floodplain row's weight under the floor


@pytest.mark.long
def test_with_the_fit_the_floodplains_row_takes_one_half_under_the_floor():
    s, x = _case("F_break", 10.0)
    s.flow_parts = "two"
    (ha, oka), (hb, okb) = _two_starts(s, MU, FIT)
    assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6
    s._floor_floodplain_half = False                   # mirrored, as without the floor
    (ha, oka), (hb, okb) = _two_starts(s, MU, FIT)
    assert not (oka and okb)


# The coupled bed-flow system of evolve


def _coupled_pair(s, scale):
    """The coupled system's Jacobian (4 n by 4 n, with sigma) and its central
    differences at the start of ``s`` with its depths times ``scale`` and
    perturbed, and how many nodes each part's floor acts on there."""
    s._take_state()
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    n, dt = s._n, 3.15576e5
    k = np.arange(n)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * scale * (1.0 + 0.01 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, zf - zt, s.b) * (1.0 + 0.05 * np.cos(k))
    s._floor_anchor = h.copy()
    old = (s.z_t, s.z_f, s.b)
    p = s._parts_two(h, sig, np.maximum(zf - zt, 0.0), s.b, s._Qn, s._Bn, s._floor_two())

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
    return J, Jn, int(p["under_c"].sum()), int(p["under_f"].sum())


def test_coupled_jacobian_with_the_floor_acting_against_differences():
    # the floodplain's floor: the sheet on 100-m cells (width held, gravel)
    s, x = _sheet(100.0, 1000.0)
    s.flow_parts = "two"
    s._energy_floor, s._friction_fit, s._outlet_fit = MU, None, False
    J, Jn, uc, uf = _coupled_pair(s, 1.0)
    assert uf == s._n and uc == 0
    assert np.max(np.abs(J - Jn)) < 1e-5 * np.max(np.abs(Jn))
    # the channel's floor: a steep in-bank gravel reach, supercritical (width held)
    s, x = _reach(100.0, 1000.0, 0.02, 100.0, 100.0, 300.0, 30.0, None)
    s.flow_parts = "two"
    s._energy_floor, s._friction_fit, s._outlet_fit = MU, None, False
    J, Jn, uc, uf = _coupled_pair(s, 1.0)
    assert uc == s._n and uf == 0
    assert np.max(np.abs(J - Jn)) < 1e-5 * np.max(np.abs(Jn))


# With the options that two flows took on since (the level junction and the level at
# base level, the scaled form, relief, the split weight)

import test_junction_level as TL                       # noqa: E402  the harness Y
import test_two_flow_level_scaled as LS                # noqa: E402


@pytest.mark.parametrize("fit", [None, FIT])
@pytest.mark.parametrize("case", [("sup", "sub", "sup"), ("sub", "sub", "sup")])
def test_level_junction_in_bank_the_floor_per_part_is_the_divided_channels(case, fit):
    # each tributary's last reach ends on the trunk's water surface, the channel
    # feeling it with its own floor (``_felt_two``), as the divided channel's
    # level is lowered by the node's own floor
    out = []
    for parts in ("divided", "two"):
        s = LS._quiet(TL._solver, *case, 1000.0, "level")
        s.flow_parts = parts
        out.append(LS._quiet(s.solve_flow, stability_floor=MU, friction_fit=fit, store=False))
    if fit is None:
        assert out[1]["floored"].any()                 # the floor acts here
    assert np.all(out[1]["floodplain_share"] == 0.0)
    assert np.max(np.abs(out[0]["h"] - out[1]["h"])) < 1e-9


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("fit", [None, FIT])
@pytest.mark.parametrize("delta", [0.0, 0.3])
@pytest.mark.parametrize("case", ["harness_band", "overbank_band", "light_y_raised"])
def test_level_jacobian_with_the_floor_against_differences(case, delta, fit, form):
    if case == "harness_band":
        s = LS._quiet(TL._solver, "sup", "sub", "sup", 1000.0, "level")
        s.flow_parts = "two"
    elif case == "overbank_band":
        s = LS._overbank_y(1000.0, "level", bank=0.3)
    else:
        s = LS._light_y("level", 0.5)
    s.hydraulics_form, s.froude_fade_width = form, delta
    s._energy_floor, s._friction_fit, s._outlet_fit = MU, fit, fit is not None
    h, sig = LS._band_state(s) if case.endswith("band") else LS._state(s)
    s._floor_anchor = h * 1.02
    if case.endswith("band") and fit is None:          # the floor acts in the felt section
        t, m = s._trib_end, s._down[s._trib_end]
        H = np.maximum(s.z_f - s.z_t, 0.0)
        v = s._felt_two(h[m], H[t], s.b[t], s._Qn[t], s._Bn[t], s._floor_two(t))
        assert v["under_c"].any()
    J, Jn = LS._rows_jacobian(s, h, sig)
    t = s._trib_end
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))
    assert np.max(np.abs(J[t] - Jn[t])) < 1e-6 * np.max(np.abs(J[t]))


@pytest.mark.parametrize("fit", [None, FIT])
@pytest.mark.parametrize("name", ["F_break", "F_backwater"])
def test_scaled_the_floor_per_part_is_the_plain_ones(name, fit):
    out = {}
    for form in ("plain", "scaled"):
        s, x = _case(name, 100.0)
        s.flow_parts, s.hydraulics_form = "two", form
        (ha, oka), (hb, okb) = _two_starts(s, MU, fit)
        assert oka and okb and np.max(np.abs(ha - hb)) < 1e-6
        out[form] = ha
    assert np.max(np.abs(out["plain"] - out["scaled"])) < 1e-10


@pytest.mark.parametrize("which", ["break_1000", "sheet_10_fit"])
def test_scaled_jacobian_with_the_floor_against_differences(which):
    if which == "break_1000":
        s, x = _case("F_break", 1000.0)
        fit = None
    else:
        s, x = _sheet(10.0, 400.0)
        fit = FIT
    s.hydraulics_form = "scaled"
    J, Jn, uc, uf = _jacobian_pair(s, fit, 3)
    assert uf > 0
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_relief_and_the_split_weight_are_refused_with_the_floor():
    s, x = _sheet(100.0, 1000.0)
    s.flow_parts = "two"
    s._floodplain_relief = 0.2
    with pytest.raises(ValueError, match="relief"):
        s.solve_flow(stability_floor=MU, friction_fit=None, store=False)
    s._floodplain_relief = 0.0
    s.split_weight = "fitted"
    with pytest.raises(ValueError, match="split_weight"):
        s.solve_flow(stability_floor=MU, friction_fit=None, store=False)
    s.solve_flow(stability_floor=None, friction_fit=None, store=False)    # without the floor: as it was
