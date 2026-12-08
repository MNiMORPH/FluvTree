"""
The equal-water-level junction rule (``junction="level"`` of the evolving-
channel solver): each tributary takes the water surface at the junction as
its base level. The lower end of its last reach is a section at the trunk's
first node with the tributary's own width, banks, valley and discharge, on
the trunk's thalweg at the trunk's depth.

The Y here: two gravel tributaries 10 km long (160 and 40 m3/s in 100 m)
join a trunk 10 km long (200 m3/s in 200 m), fixed bed and banks, depth for
radius, each reach at the bed slope of normal flow at a Froude number of 0.5
(``sub``) or 1.3 (``sup``), the bed continuous at the junction; the junction
reach is one node spacing long (docs/analysis-confluence-flow/
confluence_cases.py). docs/analysis-junction-level/ holds the checks behind
these tests.
"""
import os
import sys
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

sys.path.insert(0, os.path.dirname(__file__))
import test_dynamic_confluence as T                 # noqa: E402  the sand Y

LR = 10000.0
FR = {"sub": 0.5, "sup": 1.3}


def _y(r1, r2, rm, dx, Q=(160.0, 40.0), b=(100.0, 100.0)):
    """Nodes, thalwegs, discharges and widths of the Y (tributaries 0, 1;
    trunk 2)."""
    Qs, bs = list(Q) + [Q[0] + Q[1]], list(b) + [b[0] + b[1]]
    S = [C.slope_for_froude(FR[r], bs[k], Qs[k]) for k, r in enumerate((r1, r2, rm))]
    xt = np.arange(0.0, LR - 0.5 * dx, dx)
    xm = np.arange(LR, 2.0 * LR - 0.5 * dx, dx)
    xs = [xt, xt.copy(), xm]
    zts = [S[2] * LR + S[k] * (LR - xs[k]) for k in (0, 1)] + [S[2] * (2.0 * LR - xm)]
    return xs, zts, Qs, bs, S


def _solver(r1, r2, rm, dx, junction, Q=(160.0, 40.0), b=(100.0, 100.0), **kw):
    xs, zts, Qs, bs, S = _y(r1, r2, rm, dx, Q, b)
    nw = build_network([[], [], [0, 1]], [[2], [2], []], x=[v.copy() for v in xs],
                       z=[zts[k] + C.DEEP for k in range(3)],
                       Q=[np.full(xs[k].size, Qs[k]) for k in range(3)],
                       B=[np.full(xs[k].size, 3.0 * bs[k]) for k in range(3)],
                       x_bl=2.0 * LR, z_bl=C.DEEP, water_surface_bl="normal", Q_s_0=1.0)
    for k in range(3):
        nw.set_segment_field(k, "b_engineered", np.full(xs[k].size, bs[k]))
        nw.set_segment_field(k, "thalweg", zts[k])
    from fluvtree.closures.gravel import GravelClosure
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                     junction=junction, **kw)


def _row_by_hand(s, zt, zf, h, b):
    """The level rule's row of each tributary's last node, written out from
    single sections (psi = 1/2, no floor): z_t[t] + E_t(h_t) - z_t[m] - E_v(h_m)
    - L (S_t(h_t) + S_v(h_m)) / 2, the section below with node t's width, bank
    height, valley width and discharge."""
    rows = []
    for t in s._trib_end:
        m = s._down[t]
        own = lambda d: s._section(np.array([d]), np.array([zf[t] - zt[t]]), b[t:t + 1],
                                   s._Qn[t:t + 1], s._Bn[t:t + 1])
        a, v = own(h[t]), own(h[m])
        rows.append(zt[t] + a["E"][0] - zt[m] - v["E"][0]
                    - s._Ldown[t] * 0.5 * (a["S"][0] + v["S"][0]))
    return np.array(rows)


def test_the_row_of_a_tributary_ends_on_its_own_section_at_the_trunk_water_surface():
    # read: the row at the junction, at the solution of the flow (mean of the
    # two friction slopes, no floor)
    s = _solver("sub", "sub", "sub", 1000.0, "level")
    out = s.solve_flow(stability_floor=None, friction_fit=None)
    row = _row_by_hand(s, s.z_t, s.z_f, out["h"], s.b)
    assert np.max(np.abs(row)) < 1e-9


def test_a_tributary_ends_as_an_outlet_does_at_a_water_level_given_there():
    # read: the water surface along tributary 0. The network with the level
    # rule against tributary 0 alone, its base level at the trunk's first
    # node with the water level of the network's solution there (floor and
    # fitted weight on: the floor of the section below is node t's own, and
    # its weight that of the outlet's reach).
    s = _solver("sub", "sub", "sup", 100.0, "level")
    out = s.solve_flow()
    t, m = s._trib_end[0], s._down[s._trib_end[0]]
    xs, zts, Qs, bs, S = _y("sub", "sub", "sup", 100.0)
    nw = build_network([[]], [[]], x=[xs[0].copy()], z=[zts[0] + C.DEEP],
                       Q=[np.full(xs[0].size, Qs[0])], B=[np.full(xs[0].size, 3.0 * bs[0])],
                       x_bl=LR, z_bl=float(s.z_t[m] + C.DEEP), Q_s_0=1.0,
                       water_surface_bl="normal")
    nw.set_segment_field(0, "b_engineered", np.full(xs[0].size, bs[0]))
    nw.set_segment_field(0, "thalweg", zts[0])
    from fluvtree.closures.gravel import GravelClosure
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        one = EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                    water_level=float(out["water_surface"][m]))
    alone = one.solve_flow()
    assert np.max(np.abs(alone["water_surface"] - out["water_surface"][:t + 1])) < 1e-7


def _miss(J, F, rows):
    return np.max(np.abs(J[rows] - F[rows])) / np.max(np.abs(J[rows]))


def _bare(monkeypatch):
    """The junction terms' derivatives set to zero."""
    real = EvolvingChannelSolver._junction_rows

    def bare(self, *a, **k):
        t, part, der = real(self, *a, **k)
        return t, part, None if der is None else {key: 0.0 * v for key, v in der.items()}
    monkeypatch.setattr(EvolvingChannelSolver, "_junction_rows", bare)


@pytest.mark.parametrize("case", [("sub", "sub", "sub"), ("sup", "sub", "sub"), ("sub", "sub", "sup")])
def test_jacobian_of_the_flow_rows_at_a_junction(case, monkeypatch):
    # read: the Jacobian of the flow rows against central differences of
    # those rows, floor and fitted weight on, off the solution
    s = _solver(*case, 1000.0, "level", stability_floor=0.1, friction_fit=10.0 / 3.0)
    n, t = s._n, s._trib_end
    h = s.h * (1.0 + 0.05 * np.random.default_rng(0).standard_normal(n))

    def check():
        J = s._energy_rows(s.z_t, s.z_f, h, s.b, True)[1].toarray()
        F = np.zeros_like(J)
        for k in range(n):
            e = 1e-6 * h[k]
            hp, hm = h.copy(), h.copy()
            hp[k] += e
            hm[k] -= e
            F[:, k] = (s._energy_rows(s.z_t, s.z_f, hp, s.b)[0]
                       - s._energy_rows(s.z_t, s.z_f, hm, s.b)[0]) / (2 * e)
        return _miss(J, F, slice(0, n)), _miss(J, F, t)
    assert max(check()) < 1e-5
    _bare(monkeypatch)                    # the test reads the junction's terms
    # 1e-2 until 2026-12-08; with the corrected fitted length (the default since)
    # psi = 1 and its derivative zero where the trunk is supercritical (case 2),
    # and the junction's terms without their derivatives miss by 5.85e-3
    assert check()[1] > 3e-3


def test_jacobian_of_the_coupled_system_at_a_junction(monkeypatch):
    # read: the energy rows of the coupled system (widths following depth and
    # bank height) against central differences, in the columns of the last
    # two nodes of each tributary and the first two of the trunk; the sand Y
    # and state of tests/test_dynamic_confluence.py's Jacobian test
    s = EvolvingChannelSolver(T._network(8000.0, 4000.0), T.SAND, Xi=0.1, k_w=T._k_w(1e-2),
                              junction="level", stability_floor=0.1, friction_fit=10.0 / 3.0)
    n, dt, NT = s._n, 0.5 * T.YR, T.NT
    eta = 1.1 + 0.05 * np.sin(0.7 * np.arange(n))
    h = 0.93 * s.h
    x = np.concatenate([s.z_t, s.z_t + eta * h, h])
    old = (s.z_t, s.z_f, s.b)
    s._closed_fixed = np.zeros(n, bool)
    rows = slice(2 * n, 3 * n)

    def worst():
        res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
        J = J.toarray()
        out = 0.0
        for block in range(3):
            for node in (NT - 2, NT - 1, 2 * NT - 2, 2 * NT - 1, 2 * NT, 2 * NT + 1):
                k = block * n + node
                e = 1e-5 * (1.0 if block < 2 else x[k])
                y, z = x.copy(), x.copy()
                y[k] += e
                z[k] -= e
                column = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
                          - s._reduced(z[:n], z[n:2 * n], z[2 * n:], b, old, dt, False)[0]) / (2 * e)
                scale = np.max(np.abs(column[rows]))
                if scale > 0:
                    out = max(out, np.max(np.abs(J[rows, k] - column[rows])) / scale)
        return out
    assert worst() < 1e-5
    _bare(monkeypatch)
    assert worst() > 1e-2


@pytest.mark.parametrize("dx", [1000.0, 100.0])
def test_identical_tributaries_give_the_energy_rule(dx):
    # read: the depths at every node. Equal tributaries (100 m3/s in 100 m)
    # and a trunk of their sum (200 m3/s in 200 m) have one unit discharge:
    # the section below each tributary is the trunk's per unit width. The
    # trunk is subcritical at its first node: where it is supercritical
    # there, the level rule feels it at the tributary's critical depth
    # (tests/test_section_below.py) and the energy rule does not
    kw = dict(Q=(100.0, 100.0), b=(100.0, 100.0))
    out = [_solver("sub", "sub", "sub", dx, j, **kw).solve_flow(store=False)["h"]
           for j in ("energy", "level")]
    assert np.max(np.abs(out[0] - out[1])) < 1e-12
    # the same depths are reached by the level rule's own terms: the rows of
    # the energy rule's solution under the level rule hold
    s = _solver("sub", "sub", "sub", dx, "level", stability_floor=0.1,
                friction_fit=10.0 / 3.0, **kw)
    assert np.max(np.abs(s._energy_rows(s.z_t, s.z_f, out[0], s.b)[0])) < 1e-9


def test_the_rule_is_an_argument_of_the_process_and_is_checked():
    import fluvtree as ft
    s = _solver("sub", "sub", "sub", 1000.0, "level")
    direct = s.solve_flow(store=False)
    channel = ft.EvolvingChannel(closure=s.closure, Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                 junction="level")
    model = ft.FluvTree(s.network)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model.add(channel)
    assert channel.solver.junction == "level"
    assert np.array_equal(channel.solve_flow(store=False)["h"], direct["h"])
    with pytest.raises(ValueError):
        _solver("sub", "sub", "sub", 1000.0, "momentum")
    s._energy_form = "centered"
    with pytest.raises(ValueError):
        s._energy_rows(s.z_t, s.z_f, s.h, s.b)


def test_a_mobile_bed_with_the_level_rule_closes_its_budget_and_holds_the_row():
    # read: the level rule's row at the junction after two steps of the
    # coupled system (to the solve's tolerance, 1e-6 m), and the budget of bed
    # material (as test_dynamic_confluence.py's doubled-supply test)
    s = EvolvingChannelSolver(T._network(8000.0, 4000.0, 2.0), T.SAND, Xi=1.0,
                              k_w=T._k_w(1e-6), junction="level")
    budget, finish = [0.0], s._finish_step

    def finished():
        finish()
        sec = s._section(s.h, s.z_f - s.z_t, s.b)
        leaving = float(sec["Qc"][s._out] + sec["Qf"][s._out])
        budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - leaving)
    s._finish_step = finished
    v0 = s.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(2):
            s.evolve(1, 25 * T.YR)
            assert s.last_substeps == 1
    assert s.stored_volume() - v0 == pytest.approx(budget[0], rel=1e-6)
    assert np.max(np.abs(_row_by_hand(s, s.z_t, s.z_f, s.h, s.b))) < 1e-6


# --- a known limit, said: supercritical into supercritical ---------------------

def test_a_supercritical_tributary_into_a_supercritical_trunk_is_told_once():
    """Both tributaries and the trunk at Froude 1.3: the solve gives a
    SupercriticalJunctionWarning for each tributary, naming its last node and
    the trunk's first, once for the solver; a subcritical confluence gives
    none. The depths are those of the solve with the warning silenced."""
    from fluvtree.solvers.evolving_channel import SupercriticalJunctionWarning
    s = _solver("sup", "sup", "sup", 100.0, "level")
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        h = s.solve_flow(store=False)["h"]
        again = s.solve_flow(store=False)["h"]
    mine = [w for w in told if issubclass(w.category, SupercriticalJunctionWarning)]
    assert len(mine) == 2                               # one for each tributary, once
    m = int(s._down[s._trib_end[0]])
    for w, t in zip(mine, s._trib_end):
        assert "(nodes %d and %d)" % (int(t), m) in str(w.message)
    assert np.array_equal(h, again)
    quiet = _solver("sub", "sub", "sub", 100.0, "level")
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        quiet.solve_flow(store=False)
    assert not [w for w in told if issubclass(w.category, SupercriticalJunctionWarning)]
