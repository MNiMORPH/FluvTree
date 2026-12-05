"""
One section below every node, felt by its Froude number (docs/note-froude-fade,
docs/analysis-section-below/NOTES.md). A level offered from below (a water
level given at base level; with ``junction="level"``, the trunk's water
surface below a tributary) is felt by the section at the reach's lower end
as E_felt(h_L) = E(h_L) - integral from h_L upwards of (w(x) - x) dh, x =
dE/dh: at ``fade_width`` 0, E(max(h_L, h_c)) in a rectangular channel, its
friction slope at max(h_L, h_c); with a width delta, w = (x + delta)**2 /
(4 delta) inside the band. With ``junction="level"`` the sediment face below a
tributary's last node carries what the flow equation ends on: that section.

The Y: tests/test_junction_level.py's (gravel, 160 + 40 m3/s in 100 m each,
trunk 200 m3/s in 200 m, depth for radius, banks 30 m).
"""
import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

import mixed_regime_cases as C
import test_dynamic_confluence as T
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
    s = TJ._solver("sub", "sub", "sup", 1000.0, "level", hydraulics_form=form, fade_width=delta)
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
        return EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", g=C.G,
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
            TJ._solver("sub", "sub", "sub", 1000.0, "level", fade_width=bad)


def test_the_face_below_a_tributary_carries_the_section_below_it():
    # read: the channel's load at the face below tributary 0's last node t of
    # the sand Y, with the state set so that its section below (node t's own
    # at node m's depth) and the node above it are node t's own section: a
    # uniform reach, whose face carries node t's own load. (Under the energy
    # rule the cell below is the trunk's first node, here 1.3 times as wide
    # as its share.)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(T._network(8000.0, 4000.0), T.SAND, Xi=0.1, k_w=T._k_w(1e-2),
                                  junction="level")
    t = s._trib_end[0]
    m = s._down[t]
    h, H, b = s.h.copy(), s.z_f - s.z_t, s.b.copy()
    h[t - 1] = h[m] = h[t]
    H[t - 1], b[t - 1] = H[t], b[t]
    b[m] *= 1.3                         # the trunk's own section is not node t's
    sec = s._section(h, H, b)
    sf, _ = s._faces(h, H, b, sec, None)
    assert sec["Qc"][t] > 0
    assert sf["Qc"][t] == pytest.approx(sec["Qc"][t], rel=1e-12)
    s.junction = "energy"
    assert abs(s._faces(h, H, b, sec, None)[0]["Qc"][t] / sec["Qc"][t] - 1.0) > 1e-3


def _sand_y(**kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(T._network(8000.0, 4000.0), T.SAND, Xi=0.1, k_w=T._k_w(1e-2),
                                  junction="level", **kw)
    n = s._n
    t = s._trib_end
    m = s._down[t[0]]
    eta = 1.1 + 0.05 * np.sin(0.7 * np.arange(n))
    h = 0.93 * s.h
    h[m] = 0.9 * s._critical_depth(s._Qn[t[0]], s.b[t[0]])
    return s, np.concatenate([s.z_t, s.z_t + eta * h, h])


def _coupled_miss(s, x):
    """Largest |J - C| / largest |C| of the coupled system (widths on their
    law), in the columns of the last node of each tributary and the trunk's
    first node and over the rows of those nodes."""
    n, NT = s._n, T.NT
    dt, old = 0.5 * T.YR, (s.z_t, s.z_f, s.b)
    s._closed_fixed = np.zeros(n, bool)
    res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
    J = J.toarray()
    nodes = [NT - 1, 2 * NT - 1, 2 * NT]
    rows = [blk * n + j for blk in range(3) for j in nodes]
    out = 0.0
    for k in rows:
        # (1e-4 of the depth: the trunk node's sediment residual is of order
        # 1e7 m at this state, and a shorter step loses its digits)
        e = 1e-5 if k < 2 * n else 1e-4 * x[k]
        y, z = x.copy(), x.copy()
        y[k] += e
        z[k] -= e
        col = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
               - s._reduced(z[:n], z[n:2 * n], z[2 * n:], b, old, dt, False)[0]) / (2 * e)
        out = max(out, np.max(np.abs(J[rows, k] - col[rows])) / np.max(np.abs(col[rows])))
    return out


@pytest.mark.parametrize("kw", [dict(), dict(stability_floor=0.1, friction_fit=10.0 / 3.0),
                                dict(fade_width=0.1, hydraulics_form="scaled")])
def test_jacobian_of_the_coupled_system_where_the_trunk_is_shallow(kw, monkeypatch):
    # read: the coupled system's Jacobian against central differences at the
    # tributaries' last nodes and the trunk's first node, the trunk's depth
    # there 0.9 of tributary 0's critical depth (the section below at its
    # critical depth); and with the derivatives of the section below a
    # tributary as the face's cell below set to zero, a miss the check sees
    s, x = _sand_y(**kw)
    assert _coupled_miss(s, x) < 1e-5
    real = EvolvingChannelSolver._end_cells

    def bare(self, h, H, b, d=None):
        out = real(self, h, H, b, d)
        if d is not None:
            for side in ("dm", "dt"):
                for name in out[side]:
                    out[side][name] = {k: 0.0 * v for k, v in out[side][name].items()}
        return out
    monkeypatch.setattr(EvolvingChannelSolver, "_end_cells", bare)
    s, x = _sand_y(**kw)
    assert _coupled_miss(s, x) > 1e-2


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
        s0 = EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST)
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
            s = EvolvingChannelSolver(net, E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST, resume=True)
            h, ok = s._flow_only(tol=1e-13, max_iter=400)
        assert ok
        H = s.z_f - s.z_t
        sec = s._section(h, H, s.b)
        ratio[f] = s._faces(h, H, s.b, sec, None)[0]["Qc"][i] / sec["Qc"][i]
    assert 0.5 < ratio[1e-6] < 2.0
    assert ratio[1e-12] == pytest.approx(ratio[0.0], rel=1e-6)
