"""
One section below every node, felt by its Froude number (docs/note-froude-fade,
docs/analysis-section-below/NOTES.md). A level offered from below (a water
level given at base level; with ``junction="level"``, the trunk's water
surface below a tributary) is felt by the section at the reach's lower end
as E_felt(h_L) = E(h_L) - integral from h_L upwards of (w(x) - x) dh, x =
dE/dh: at ``froude_fade_width`` 0, E(max(h_L, h_c)) in a rectangular channel, its
friction slope at max(h_L, h_c); with a width delta, w = (x + delta)**2 /
(4 delta) inside the band.

The Y: tests/test_junction_level.py's (gravel, 160 + 40 m3/s in 100 m each,
trunk 200 m3/s in 200 m, depth for radius, banks 30 m).
"""
import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

import mixed_regime_cases as C
import test_junction_level as TJ
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

Q0, B0 = 160.0, 100.0                       # tributary 0
q0 = Q0 / B0


def _one(s, j, d, H, b):
    """Node j's own section at depth d (no floor)."""
    return s._section(np.array([d]), np.array([H]), np.array([b]), s._Qn[j:j + 1], s._Bn[j:j + 1])


def _closed(hL, delta):
    """The note's E_felt of a rectangular channel of unit discharge q0."""
    hc = (q0 * q0 / C.G) ** (1 / 3.0)
    E = lambda h: h + q0 * q0 / (2 * C.G * h * h)
    X = lambda h: 1.0 - (hc / h) ** 3
    if delta == 0:
        return E(max(hL, hc))
    w = lambda x: (x + delta) ** 2 / (4 * delta) if abs(x) < delta else max(x, 0.0)
    top = brentq(lambda h: X(h) - delta, 0.5 * hc, 3 * hc, xtol=1e-15)
    return E(max(hL, top)) - quad(lambda h: w(X(h)), min(hL, top), top, epsabs=1e-14,
                                  epsrel=1e-13, limit=200)[0]


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("delta", [0.0, 0.1])
def test_the_energy_head_felt_is_the_notes(form, delta):
    # read: E_felt of tributary 0's section against the depth offered, below,
    # in and above the band, and its slope against w(x)
    s = TJ._solver("sub", "sub", "sup", 1000.0, "level", hydraulics_form=form, froude_fade_width=delta)
    sec = (np.array([30.0]), np.array([B0]), np.array([Q0]), np.array([3.0 * B0]))
    hc = (q0 * q0 / C.G) ** (1 / 3.0)
    for r in (0.613, 0.98, 1.0, 1.03, 1.2):
        hL = r * hc
        felt = lambda v: s._felt(np.array([v]), *sec)[1][0]
        assert felt(hL) == pytest.approx(_closed(hL, delta), abs=1e-10)
        x = 1.0 - (hc / hL) ** 3
        slope = (felt(hL + 1e-6) - felt(hL - 1e-6)) / 2e-6
        # (at critical depth the slope has a kink in it: 3 / h_c times the step)
        assert slope == pytest.approx(s._fade_weight(np.array([x]))[0][0], abs=1e-5)
    # above every range nothing changes, to the bit
    hL = 1.2 * hc
    h_s, E_f, E_s = s._felt(np.array([hL]), *sec)
    assert h_s[0] == hL and E_f[0] == E_s[0]


@pytest.mark.parametrize("form", ["plain", "scaled"])
def test_a_tributary_above_a_shallow_trunk_ends_on_its_critical_depth(form):
    # read: the level rule's row of tributary 0's last node, written out from
    # single sections, at the solution of the flow (mean of the two friction
    # slopes, no floor). The trunk (Froude 1.3, 0.392 m) is shallower than
    # tributary 0's critical depth (0.639 m): the section below is node t's
    # own at its critical depth. (Before the fade: at the trunk's depth,
    # E 1.24 m against 0.96 m.)
    s = TJ._solver("sub", "sub", "sup", 1000.0, "level", hydraulics_form=form)
    out = s.solve_flow(stability_floor=None, friction_fit=None)
    h, zt, H, b = out["h"], s.z_t, s.z_f - s.z_t, s.b
    t = s._trib_end[0]
    m = s._down[t]
    hc = s._critical_depth(s._Qn[t], b[t])
    assert h[m] < 0.7 * hc
    a, v = _one(s, t, h[t], H[t], b[t]), _one(s, t, hc, H[t], b[t])
    row = zt[t] + a["E"][0] - zt[m] - v["E"][0] - s._Ldown[t] * 0.5 * (a["S"][0] + v["S"][0])
    assert abs(row) < 1e-9


def _reach(water_level, form="plain"):
    """One gravel reach of Froude 1.3 (tributary 0's section, 10 km on
    1,000-m nodes) with a water level given at base level."""
    S = C.slope_for_froude(1.3, B0, Q0)
    x = np.arange(0.0, 10000.0 - 1.0, 1000.0)
    zt = S * (10000.0 - x)
    nw = build_network([[]], [[]], x=[x], z=[zt + C.DEEP], Q=[np.full(x.size, Q0)],
                       B=[np.full(x.size, 3.0 * B0)], x_bl=10000.0, z_bl=C.DEEP, Q_s_0=1.0,
                       water_surface_bl=water_level)
    nw.set_segment_field(0, "b_engineered", np.full(x.size, B0))
    nw.set_segment_field(0, "thalweg", zt)
    from fluvtree.closures.gravel import GravelClosure
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                     hydraulics_form=form)


@pytest.mark.parametrize("form", ["plain", "scaled"])
def test_a_water_level_below_critical_at_base_level_is_felt_at_critical_depth(form):
    # read: the outlet's energy row at the solution, written out from single
    # sections: the section at base level is the outlet node's own at its
    # critical depth, the level (0.3 m over the thalweg there) below it
    s = _reach(0.3, form)
    out = s.solve_flow(stability_floor=None, friction_fit=None)
    o, h, H, b = s._out, out["h"], s.z_f - s.z_t, s.b
    hc = s._critical_depth(s._Qn[o], b[o])
    zt_bl = s.z_bl - H[o]
    assert 0.3 < 0.5 * hc
    a, v = _one(s, o, h[o], H[o], b[o]), _one(s, o, hc, H[o], b[o])
    row = s.z_t[o] + a["E"][0] - s._Ldown[o] * a["S"][0] - (zt_bl + v["E"][0])
    assert abs(row) < 1e-9


def test_the_width_of_the_fade_is_checked():
    for bad in (-0.1, 1.0):
        with pytest.raises(ValueError):
            TJ._solver("sub", "sub", "sub", 1000.0, "level", froude_fade_width=bad)


def test_the_face_below_a_cell_whose_upper_neighbor_dries_is_finite():
    # read: the channel's load at the face below node 5 of a gravel reach
    # (tests/test_evolving_channel.py's, after one step of 50 yr) over node
    # 5's own, with the nodes above it at f times the discharge (water
    # joining along the reach), the flow solved on that bed. The ratio
    # carried from the cell above would grow without bound as f falls (285
    # and 7,346 times the cell's own at f = 1e-6 and 1e-12); counted by the
    # part of the discharge that cell carries, the face goes to its form at a
    # head, the same at f = 0 as in the limit
    import test_evolving_channel as E
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # a flat floodplain: with the default relief the flow alone at f = 1e-12
        # does not reach tol 1e-13 (docs/analysis-relief-floor/NOTES.md, P4)
        s0 = EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST,
                                   floodplain_relief=0.0)
        s0.evolve(1, 50 * E.YR)
    i, ratio = 5, {}
    for f in (1e-6, 1e-12, 0.0):
        net = E._net(2.0)
        for name in ("z", "thalweg", "b", "h"):
            net.set_segment_field(0, name, np.asarray(s0.network.get_segment_field(0, name)).copy())
        Q = np.full(s0._n, float(s0._Qn[0]))
        Q[:i] *= f
        net.set_segment_field(0, "Q", Q)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(net, E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST, resume=True,
                                      floodplain_relief=0.0)
            h, ok = s._flow_only(tol=1e-13, max_iter=400)
        assert ok
        H = s.z_f - s.z_t
        sec = s._section(h, H, s.b)
        ratio[f] = s._faces(h, H, s.b, sec, None)[0]["Qc"][i] / sec["Qc"][i]
    assert 0.5 < ratio[1e-6] < 2.0
    assert ratio[1e-12] == pytest.approx(ratio[0.0], rel=1e-6)
