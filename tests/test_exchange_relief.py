"""The lateral exchange's cost (``exchange_cost="dissipative"``) on a floodplain
with relief, and the floodplain's shape (docs/analysis-exchange-relief/NOTES.md).

AW, 2026-12-08: the floodplain floods first in its depressions, deeper water
over a smaller area, not a thin film. With relief, the crossing water's route
over the floodplain is that of the WETTED bands (width W F, their own mean
depth d), reaching over W F / 2 + p (W - W F) / 2 of each half-width (p the
depressions' position, ``_depression_position``). The floodplain's elevations
are spread evenly (``_floodplain_shape="even"``, the uniform CDF) or
exponentially above the lowest ground ("exponential", the CDF of the bedrock
floor's cover factor 1 - exp(-h/H)).
"""

import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C                          # noqa: E402
import test_two_flow as T                               # noqa: E402
import test_exchange_cost as X                          # noqa: E402

from fluvtree.closures.gravel import GravelClosure      # noqa: E402


def _relief(s, rel, shape="even", pos=0.0):
    s._floodplain_relief, s._floodplain_shape, s._depression_position = rel, shape, pos
    return s


def _ends(s):
    i = s._inn
    if s.junction == "level":
        i = i[~np.isin(i, s._trib_end)]
    return i, s._down[i], s._q_share[i], s._Ldown[i]


def _terms(s, h, sig, terms=("head", "route")):
    """T_c, T_f of every reach at (h, sig) with ``terms`` charged."""
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    i, dn, w, L = _ends(s)
    p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
    saved, s._exchange_terms = s._exchange_terms, terms
    try:
        return s._exchange_two(h, sig, Hp, s.b, s._Qn, s._Bn, p, i, dn, w, L)
    finally:
        s._exchange_terms = saved


def _terms_against_differences(s, h, sig):
    """The largest error of the exchange terms' derivatives (``_Fwd``) against
    central differences, node by node, and their largest derivative."""
    n = s._n
    i, dn, _, _ = _ends(s)
    Tc, Tf = _terms(s, h, sig)
    v = np.concatenate([h, sig])
    err, big = 0.0, 0.0
    for c in range(2 * n):
        d = 1e-6 * abs(v[c]) + 1e-12
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Pp, Pm = _terms(s, vp[:n], vp[n:]), _terms(s, vm[:n], vm[n:])
        node, k = c % n, int(c >= n)
        for TT, a, b in ((Tc, Pp[0], Pm[0]), (Tf, Pp[1], Pm[1])):
            ana = np.where(i == node, TT.d[k], 0.0) + np.where(dn == node, TT.d[2 + k], 0.0)
            err = max(err, np.max(np.abs((a.v - b.v) / (2 * d) - ana)))
            big = max(big, np.max(np.abs(ana)))
    return err, big


# The exponential shape


def test_exponential_bands_against_a_direct_mean():
    s, x = T._case("F_backwater", 500.0)
    _relief(s, 0.2, "exponential")
    X_ = np.array([0.001, 0.01, 0.05, 0.2, 0.3, 0.7, 2.2])        # over the bank top
    y, F, m, dm, d, dd, dF = s._bands(X_)
    N = 200000
    q = (np.arange(N) + 0.5) / N
    e = -0.2 * np.log1p(-q)                           # the ground over the bank top
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    dk, wk = s._wet_band_points(X_, 0.2)
    load = (wk * np.where(wk > 0, c._unit_sediment_discharge(dk, np.full(dk.shape, 0.005)), 0.0)
            ).sum(axis=0)
    for k, xk in enumerate(X_):
        dep = np.maximum(xk - e, 0.0)
        wet = dep > 0
        assert abs(y[k] / dep.mean() - 1) < 5e-5
        assert abs(F[k] / wet.mean() - 1) < 1e-3          # (a count of the wet bands)
        assert abs(m[k] / (dep ** (5 / 3)).mean() - 1) < 5e-5
        assert abs(d[k] / (dep.sum() / wet.sum()) - 1) < 1e-3
        direct = np.where(wet, c._unit_sediment_discharge(np.where(wet, dep, 1.0),
                                                          np.full(N, 0.005)), 0.0).mean()
        assert abs(load[k] / direct - 1) < 2e-5          # (the law's own corner, NOTES)
    eps = 1e-6
    hi, lo = s._bands(X_ + eps), s._bands(X_ - eps)
    for val, j in ((F, 0), (dm, 2), (dd, 4), (dF, 1)):
        assert np.max(np.abs((hi[j] - lo[j]) / (2 * eps) - val)) < 1e-7 * max(1.0, np.max(np.abs(val)))


def test_exponential_plain_equals_scaled_with_the_cost():
    out = []
    for form in ("plain", "scaled"):
        s, x = X._case("F_banks_fall", 200.0, "rough_debord")
        _relief(s, 0.2, "exponential", 0.5)
        s.hydraulics_form = form
        out.append(s.solve_flow(stability_floor=None, friction_fit=None, store=False))
    assert out[0]["floodplain_share"].max() > 0.05
    assert np.max(np.abs(out[0]["h"] - out[1]["h"])) < 1e-10


# The Jacobian with relief, where the route acts on partly wetted bands


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("pos", [0.0, 1.0])
@pytest.mark.parametrize("shape, rel", [("even", 0.5), ("exponential", 0.2)])
def test_jacobian_with_relief(shape, rel, pos, form):
    s, x = X._case("F_backwater", 500.0, "plain")
    _relief(s, rel, shape, pos)
    s.hydraulics_form = form
    h, sig = X._state(s, ramp=0.4)
    over = h - (s.z_f - s.z_t)
    F = s._bands(over)[1]
    assert np.all((F > 0) & (F < 1))                   # every node partly wet
    X._check(s, h, sig, need=(False, True, True))
    err, big = _terms_against_differences(s, h, sig)
    assert err < 1e-6 * big


@pytest.mark.parametrize("pos", [0.0, 1.0])
@pytest.mark.parametrize("shape", ["even", "exponential"])
def test_jacobian_with_relief_at_a_junction_near_the_onset(shape, pos):
    net, s = T._beaver_y("two")
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
    s.exchange_cost = "dissipative"
    s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
    _relief(s, 0.2, shape, pos)
    h, sig = X._state(s, a=0.03, c=0.05)
    X._check(s, h, sig, need=(False, False, True))
    err, big = _terms_against_differences(s, h, sig)
    assert err < 1e-6 * big


# The route is that of the wetted bands


@pytest.mark.parametrize("pos", [0.0, 0.5, 1.0])
@pytest.mark.parametrize("shape, rel", [("even", 0.5), ("exponential", 0.2)])
def test_the_route_is_that_of_the_wetted_bands(shape, rel, pos):
    # sum over the parts of Q_p T_p is L P (the route's power); P is formed
    # here from the bands: the floodplain's over the wetted width W F at the
    # wetted bands' depth d, the lateral velocity at the bank |dQ| / (2 L F_r d)
    s, x = X._case("F_backwater", 500.0, "plain")
    _relief(s, rel, shape, pos)
    h, sig = X._state(s, ramp=0.4)
    Tc, Tf = _terms(s, h, sig, ("route",))
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    i, dn, w, L = _ends(s)
    p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
    Qf, Q, b, W = p["Qf"], s._Qn, s.b, s._Bn - s.b
    _, F, _, _, d, _, _ = s._bands(h - Hp)
    Qbf = 0.5 * (Qf[i] + w * Qf[dn])
    Qbc = 0.5 * ((Q[i] - Qf[i]) + w * (Q[dn] - Qf[dn]))
    dQ = w * Qf[dn] - Qf[i]
    q = np.abs(dQ) / (2 * L)
    g2 = s._geometry_two(h, Hp, b, s._Bn)["g2"]
    uf = np.sqrt(g2) * sig
    uc = (Q - Qf) / (b * h)
    Wf = 0.5 * (W[i] * F[i] + W[dn] * F[dn])
    fb = Wf / (0.5 * (W[i] + W[dn]))
    fr = fb / (fb + pos * (1 - fb))
    db, hb, bb = 0.5 * (d[i] + d[dn]), 0.5 * (h[i] + h[dn]), 0.5 * (b[i] + b[dn])
    ubf, ubc = 0.5 * (uf[i] + uf[dn]), 0.5 * (uc[i] + uc[dn])
    P = 0.0
    for dd, K, wd, u, v0 in ((db, s._Kfp, Wf, ubf, q / (fr * db)), (hb, s._K, bb, ubc, q / hb)):
        P = P + dd ** (-1 / 3) * wd / K ** 2 * ((u * u + v0 * v0 / 3) ** 1.5 - np.abs(u) ** 3)
    LP = Qbc * Tc.v + Qbf * Tf.v
    assert np.min(fb) < 0.99
    assert np.max(np.abs(LP / (L * P) - 1)) < 1e-8      # (round-off of a difference of cubes)


def test_the_position_acts_only_where_the_bands_are_partly_wet():
    T_ = {}
    # every node over its highest band (2 rel above the bank top) at 0.1, not at 0.5
    for rel in (0.1, 0.5):
        for pos in (0.0, 1.0):
            s, x = X._case("F_backwater", 500.0, "plain")
            _relief(s, rel, "even", pos)
            h, sig = X._state(s, ramp=0.4)
            T_[rel, pos] = _terms(s, h, sig, ("route",))[1].v
    assert np.array_equal(T_[0.1, 0.0], T_[0.1, 1.0])
    assert np.min(T_[0.5, 1.0] / T_[0.5, 0.0]) > 1.01   # scattered depressions: a longer route


# Where no water crosses


@pytest.mark.parametrize("shape", ["even", "exponential"])
@pytest.mark.parametrize("name", ["U_Fr0.5", "L_Fr0.5_high"])
def test_in_bank_with_relief_it_is_the_divided_channel(name, shape):
    s, x = T._case(name, 200.0)
    a = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    rel = 0.5 * np.min(s.z_f - s.z_t - a["h"])         # the lowest ground still above the water
    _relief(s, rel, shape, 0.5)
    a = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    s.flow_parts, s.exchange_cost = "two", "dissipative"
    b = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    assert np.all(b["floodplain_share"] == 0.0)
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


@pytest.mark.parametrize("shape", ["even", "exponential"])
def test_uniform_flow_over_the_banks_with_relief_is_unchanged(shape):
    out = []
    for ex in (None, "dissipative"):
        s, x = T._case("F_uniform_mild", 200.0, "plain")
        _relief(s, 0.1, shape, 0.5)        # (the ground from the bank top up)
        s.flow_parts, s.exchange_cost = "two", ex
        out.append(s.solve_flow(stability_floor=None, friction_fit=None, store=False))
    assert out[0]["floodplain_share"].max() > 0.2
    assert np.max(np.abs(out[0]["h"] - out[1]["h"])) < 1e-12


def test_a_position_off_its_range_is_refused():
    s, x = X._case("F_backwater", 500.0)
    _relief(s, 0.2, "even", -0.1)
    with pytest.raises(ValueError):
        s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    s._depression_position, s._floodplain_shape = 0.0, "gaussian"
    with pytest.raises(ValueError):
        s.solve_flow(stability_floor=None, friction_fit=None, store=False)


def test_shape_and_position_default():
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
    assert E._floodplain_shape == "even" and E._depression_position == 0.0
