"""
A confluence in the dynamic-channel solver (AW, 2026-11-30: "one of the core
purposes" of FluvTree). Sand river: two tributaries join a trunk that carries the
sum of their discharges; slope 1.5e-4 everywhere at the start, which with each head
supplied at its own equilibrium load is a steady state of the base model.

Below a confluence the trunk's first cell is shared: the face below each tributary
has the mean of the tributary's widths and of that tributary's share, by
discharge, of the trunk cell's widths.
"""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs",
                                "analysis-stage2-benchmark"))
from rivers import RIVERS, YR, k_w_for_widening_time         # noqa: E402

from fluvtree.processes import build_network                 # noqa: E402
from fluvtree.solvers import FiniteVolumeSolver              # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402

SAND = RIVERS["sand"]["c"]
S = 1.5e-4
XT = np.arange(0.0, 60e3 + 1.0, 2e3)        # tributaries: last node at 60 km
XM = np.arange(61e3, 200e3 + 1.0, 2e3)      # trunk from 61 km (1 km junction gap)
XM_BL = XM[-1] + 2e3
NT = XT.size


def _network(Q0, Q1, supply_factor=None):
    """Tributaries of discharge ``Q0`` and ``Q1`` in valleys 5/3 m wide per m3/s
    (10 km at 6,000 m3/s). Heads supplied at the closure's load of the starting
    slope (``S0``), or, with ``supply_factor``, each at that many times the load
    of a tributary of discharge ``Q0`` (the network's one ``Q_s_0``)."""
    zm = S * (XM_BL - XM)
    zt = zm[0] + S * (XM[0] - XT)
    Q = [np.full(NT, Q0), np.full(NT, Q1), np.full(XM.size, Q0 + Q1)]
    kw = dict(S0=S) if supply_factor is None else dict(
        Q_s_0=supply_factor * float(SAND.sediment_discharge(Q0, S)))
    return build_network(
        [[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
        z=[zt.copy(), zt.copy(), zm.copy()], Q=Q, B=[q * 5.0 / 3.0 for q in Q],
        x_bl=XM_BL, z_bl=0.0, water_surface_bl="normal", **kw)


def _k_w(years):
    return k_w_for_widening_time(dict(c=SAND, Q=6000.0, S0=S), years)


def _face_loads(s):
    H = s.z_f - s.z_t
    sec = s._section(s.h, H, s.b)
    faces, _ = s._faces(s.h, H, s.b, sec, s._face_slope(s.z_t, sec))
    return faces["Qc"] + faces["Qf"]


@pytest.mark.parametrize("Q0, Q1", [(6000.0, 6000.0), (8000.0, 4000.0)])
def test_a_confluence_at_its_steady_state_stays_there(Q0, Q1):
    """Full exchange, banks that respond at once, each head at its equilibrium
    load; ten steps of 100 yr. Expected, for equal and for unequal tributaries:
    no width, bank height or floodplain elevation changes (to 1e-5 of itself, and
    1 mm), and the two loads that arrive at the junction sum to what the trunk's
    first face carries on."""
    rn = _network(Q0, Q1)
    s = EvolvingChannelSolver(rn, SAND, Xi=1.0, k_w=_k_w(1e-6), floodplain_relief=0.0)
    b0, H0, zf0 = s.b.copy(), (s.z_f - s.z_t).copy(), s.z_f.copy()
    assert b0[NT - 1] + b0[2 * NT - 1] == pytest.approx(b0[2 * NT], rel=1e-6)   # widths as Q
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(10):
            s.evolve(1, 100 * YR)
            assert s.last_substeps == 1
    np.testing.assert_allclose(s.b, b0, rtol=1e-5)
    np.testing.assert_allclose(s.z_f - s.z_t, H0, rtol=1e-5)
    assert np.max(np.abs(s.z_f - zf0)) < 1e-3
    load = _face_loads(s)
    assert load[NT - 1] + load[2 * NT - 1] == pytest.approx(load[2 * NT], rel=1e-6)


@pytest.mark.long
def test_a_confluence_with_a_doubled_supply_follows_the_base_model():
    """Equal tributaries, full exchange, instant banks, each head at twice its
    equilibrium load, the same number for the base model; 40 steps of 25 yr, the
    base model in the same parts. Expected: one part a step; the budget of bed
    material closes (supply at the two heads less outflow); the head rises by
    more than 10 m; and the floodplain stays within 0.15 m of the base model's
    bed at every node of the three segments (0.081 m when written)."""
    rn, rb = _network(6000.0, 6000.0, 2.0), _network(6000.0, 6000.0, 2.0)
    s = EvolvingChannelSolver(rn, SAND, Xi=1.0, k_w=_k_w(1e-6), floodplain_relief=0.0)
    fv = FiniteVolumeSolver(rb, SAND)
    assert np.allclose(s._supply[s._supply > 0], rn.graph.graph["Q_s_0"], rtol=1e-12)
    assert np.count_nonzero(s._supply) == 2
    budget, finish = [0.0], s._finish_step

    def finished():
        finish()
        sec = s._section(s.h, s.z_f - s.z_t, s.b)
        leaving = float(sec["Qc"][s._out] + sec["Qf"][s._out])
        budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - leaving)
    s._finish_step = finished
    zf0, v0 = s.z_f.copy(), s.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(40):
            s.evolve(1, 25 * YR)
            assert s.last_substeps == 1
            for part in s.last_substep_lengths:
                fv._zold2 = None
                fv.evolve(nt=1, dt=part, step_control=False)
    assert s.stored_volume() - v0 == pytest.approx(budget[0], rel=1e-6)
    zb = np.concatenate([rb.get_segment_field(i, "z") for i in rb.segment_ids])
    assert s.z_f[0] - zf0[0] > 10.0
    assert np.max(np.abs(s.z_f - zb)) < 0.15
    np.testing.assert_allclose(s.z_f[:NT], s.z_f[NT:2 * NT], rtol=0, atol=1e-9)   # the two alike


def test_jacobian_at_a_confluence_matches_differences_of_the_residual():
    """Unequal tributaries, weak exchange, banks of widening time 0.01 yr, a state
    set by hand in which the banks retreat (so that the widths, the trunk's among
    them, answer to depth) and bank heights change along each segment. All three blocks
    of rows, each at its own size, in the columns of the last two nodes of each
    tributary and the first two of the trunk, by central differences."""
    rn = _network(8000.0, 4000.0)
    s = EvolvingChannelSolver(rn, SAND, Xi=0.1, k_w=_k_w(1e-2))
    n, dt = s._n, 0.5 * YR
    # banks a little higher than the flow is deep, and the flow shallower than at
    # the start, so that the banks are retreating and every width answers to depth
    eta = 1.1 + 0.05 * np.sin(0.7 * np.arange(n))
    h = 0.93 * s.h
    x = np.concatenate([s.z_t, s.z_t + eta * h, h])
    old = (s.z_t, s.z_f, s.b)
    s._closed_fixed = np.zeros(n, bool)
    res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
    assert np.all(np.abs(b / s.b - 1) > 1e-3)                    # the widths did move
    J = J.toarray()
    for block in range(3):
        for node in (NT - 2, NT - 1, 2 * NT - 2, 2 * NT - 1, 2 * NT, 2 * NT + 1):
            k = block * n + node
            e = 1e-5 * (1.0 if block < 2 else x[k])
            y, z = x.copy(), x.copy()
            y[k] += e
            z[k] -= e
            column = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
                      - s._reduced(z[:n], z[n:2 * n], z[2 * n:], b, old, dt, False)[0]) / (2 * e)
            for rows in (slice(0, n), slice(n, 2 * n), slice(2 * n, 3 * n)):
                scale = np.max(np.abs(column[rows]))
                if scale > 0:
                    assert np.max(np.abs(J[rows, k] - column[rows])) < 1e-4 * scale


# ---------------------------------------------------------------------- #
# One river joined to one river (AW, 2026-11-30)
# ---------------------------------------------------------------------- #

def _one_and_two_segments(r, Qs, cut, gap=1.0):
    """The same river as one segment, and as two in series that meet after node
    ``cut - 1``; ``gap`` stretches the distance across the junction (1: as in the
    single segment)."""
    from rivers import x_bl
    X = r["X"]
    z = r["S0"] * (x_bl(r) - X)
    Q, B = np.full(X.size, r["Q"]), np.full(X.size, r["B"])
    kw = dict(x_bl=x_bl(r) + (gap - 1.0) * (X[1] - X[0]), z_bl=0.0, water_surface_bl="normal", Q_s_0=Qs)
    one = build_network([[]], [[]], x=[X.copy()], z=[z.copy()], Q=[Q.copy()],
                        B=[B.copy()], **kw)
    X2 = X[cut:] + (gap - 1.0) * (X[1] - X[0])
    two = build_network([[], [0]], [[1], []], x=[X[:cut].copy(), X2],
                        z=[z[:cut].copy(), z[cut:].copy()], Q=[Q[:cut].copy(), Q[cut:].copy()],
                        B=[B[:cut].copy(), B[cut:].copy()], **kw)
    return one, two


@pytest.mark.parametrize("river, Xi, cut", [
    ("sand", 0.1, 30), ("sand", 0.1, 3), ("gravel", 0.01, 3)])
def test_two_segments_in_series_are_the_system_of_the_river_they_make(river, Xi, cut):
    """Unit-like form of the next test, which is in the long tier: at a state off
    the solution (thalweg, floodplain and depth moved by up to 5 % of a meter, and
    of themselves, node to node), the river given as two segments joined one to
    one has the residual, the widths and the Jacobian of the river as one segment,
    bit for bit; with the distance across the junction stretched by half a cell,
    they differ."""
    from fluvtree.closures.gravel import GravelClosure
    r = RIVERS[river]
    c = r["c"] if river == "sand" else GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    k_w = k_w_for_widening_time(r, 0.07)
    first = EvolvingChannelSolver(_one_and_two_segments(r, 1e-6, cut)[0], c, Xi=Xi, k_w=k_w)
    sec = first._section(first.h, first.z_f - first.z_t, first.b)
    Qs = 2.0 * float((sec["Qc"] + sec["Qf"])[0])

    def system(network):
        s = EvolvingChannelSolver(network, c, Xi=Xi, k_w=k_w)
        e = 0.05 * np.sin(np.arange(s._n))
        res, b, J = s._reduced(s.z_t + e, s.z_f + 0.5 * e, s.h * (1 + e), s.b.copy(),
                               (s.z_t.copy(), s.z_f.copy(), s.b.copy()), 5 * YR, True)
        return res, b, J.toarray()

    one, two = _one_and_two_segments(r, Qs, cut)
    assert len(list(one.segment_ids)) == 1 and len(list(two.segment_ids)) == 2
    a, b = system(one), system(two)
    assert np.max(np.abs(a[0])) > 0.1                             # a residual worth comparing
    for x, y in zip(a, b):
        assert np.array_equal(x, y)
    far = system(_one_and_two_segments(r, Qs, cut, gap=1.5)[1])
    assert np.max(np.abs(far[0] - a[0])) > 1e-4


@pytest.mark.long
@pytest.mark.parametrize("river, Xi, factor, dt_yr, steps, cut", [
    ("sand", 0.1, 2.0, 5.0, 20, 30),        # a doubled supply, the join in mid-reach
    ("sand", 0.1, 2.0, 5.0, 20, 3),         # the join near the head
    ("gravel", 0.01, 2.0, 1.0, 2, 3),       # the head channel fills and is erased
])
def test_two_segments_in_series_are_the_river_they_make(river, Xi, factor, dt_yr, steps, cut):
    """A river given as two segments joined one to one is the same river as one
    segment: after the same steps, floodplain, thalweg, width and depth agree at
    every node, in the same number of parts, with the same channels erased. (That
    the comparison can see the junction: with the distance across it stretched
    by half a cell, the two do differ.)"""
    from fluvtree.closures.gravel import GravelClosure
    r = RIVERS[river]
    c = r["c"] if river == "sand" else GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    k_w = k_w_for_widening_time(r, 0.07)
    # the gravel case carries the series through the erasing of a channel,
    # which needs a flat floodplain (the relief floor erases none)
    flat = dict(floodplain_relief=0.0) if river == "gravel" else {}
    first = EvolvingChannelSolver(_one_and_two_segments(r, 1e-6, cut)[0], c, Xi=Xi, k_w=k_w, **flat)
    sec = first._section(first.h, first.z_f - first.z_t, first.b)
    Qs = factor * float((sec["Qc"] + sec["Qf"])[0])

    def run(network):
        s = EvolvingChannelSolver(network, c, Xi=Xi, k_w=k_w, **flat)
        parts = erased = 0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            warnings.filterwarnings("error", message=".*did not converge.*")
            for _ in range(steps):
                s.evolve(1, dt_yr * YR)
                parts += s.last_substeps
                erased += s.last_erased
        return s, parts, erased

    one, two = _one_and_two_segments(r, Qs, cut)
    assert len(list(one.segment_ids)) == 1 and len(list(two.segment_ids)) == 2
    (s1, p1, e1), (s2, p2, e2) = run(one), run(two)
    assert (p1, e1) == (p2, e2)
    if river == "gravel":
        assert e1 == 1
    for name in ("z_f", "z_t", "b", "h"):
        np.testing.assert_allclose(getattr(s2, name), getattr(s1, name), rtol=1e-12, atol=1e-12)
    if river == "sand" and cut == 30:
        s3 = run(_one_and_two_segments(r, Qs, cut, gap=1.5)[1])[0]
        assert np.max(np.abs(s3.z_f - s1.z_f)) > 1e-4


# ---------------------------------------------------------------------- #
# A tributary with no channel where it meets the trunk (AW, 2026-11-30)
# ---------------------------------------------------------------------- #

def _twin_tributaries_one_without_a_channel(ncells, floodplain_relief=0.0, **kw):
    """Two equal sand tributaries and their trunk at Xi = 0.1 and banks of
    widening time 0.07 yr, each head at the load of the solver's own initial
    tributary channel (a steady state); then the channel of tributary 1 is taken
    away over its last ``ncells`` cells: thalweg and floodplain at their mean over
    the valley, the water surface kept, the cells marked as having none. A flat
    floodplain unless ``floodplain_relief`` is given (the long test's births need
    one); ``kw``: further arguments of the solver."""
    k_w = _k_w(0.07)
    kw = dict(kw, floodplain_relief=floodplain_relief)

    def network(Qs):
        zm = S * (XM_BL - XM)
        zt = zm[0] + S * (XM[0] - XT)
        Q = [np.full(NT, 6000.0)] * 2 + [np.full(XM.size, 12000.0)]
        return build_network(
            [[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
            z=[zt.copy(), zt.copy(), zm.copy()], Q=Q, B=[q * 5.0 / 3.0 for q in Q],
            x_bl=XM_BL, z_bl=0.0, water_surface_bl="normal", Q_s_0=Qs)
    first = EvolvingChannelSolver(network(1e-6), SAND, Xi=0.1, k_w=k_w, **kw)
    sec = first._section(first.h, first.z_f - first.z_t, first.b)
    s = EvolvingChannelSolver(network(float((sec["Qc"] + sec["Qf"])[0])), SAND, Xi=0.1, k_w=k_w, **kw)
    gone = np.zeros(s._n, bool)
    gone[2 * NT - ncells:2 * NT] = True
    mean = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
    surface = s.z_t + s.h
    s.z_t, s.z_f = np.where(gone, mean, s.z_t), np.where(gone, mean, s.z_f)
    s.h = np.where(gone, surface - mean, s.h)
    s._closed = gone.copy()
    return s


@pytest.mark.long
@pytest.mark.parametrize("ncells, steps", [(3, 200), (NT, 40)])
def test_a_tributary_with_no_channel_at_the_junction_cuts_one_again(ncells, steps):
    """Steps of 5 yr at a steady supply. A valley floor with no channel carries
    less than the supply, so it steepens and then cuts; a channel forms in a cell
    once it has cut down by as much as the channel holds. Expected, with three
    cells stripped: a channel forms in each, none is erased, and after 1,000 yr
    the tributary is its twin again at the junction (floodplain within 1 mm,
    width and bank height within 0.1 %). With the whole tributary stripped
    (200 yr): channels form in most of its cells, some of them more than once (a
    new channel can fill again); at least 25 of the 31 have one at the end. In
    both: no solve is left unconverged, the budget of bed material closes, and
    the loads of the two tributaries sum into the trunk."""
    s = _twin_tributaries_one_without_a_channel(ncells)
    budget, finish = [0.0], s._finish_step

    def finished():
        finish()
        sec = s._section(s.h, s.z_f - s.z_t, s.b)
        budget[0] += s.last_substep_lengths[-1] * (
            s._supply.sum() - float(sec["Qc"][s._out] + sec["Qf"][s._out]))
    s._finish_step = finished
    v0, formed, erased, time = s.stored_volume(), 0, 0, 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)           # NumPy's, in cells with no bank
        warnings.filterwarnings("error", message=".*did not converge.*")
        for _ in range(steps):
            s.evolve(1, 5 * YR)
            formed += s.last_births
            erased += s.last_erased
            time += 5 * YR
    if ncells == 3:
        assert formed == 3 and erased == 0 and not s._closed.any()
    else:
        assert formed >= 25 and int(s._closed[NT:2 * NT].sum()) <= 6
        assert not s._closed[:NT].any() and not s._closed[2 * NT:].any()
    assert abs(s.stored_volume() - v0 - budget[0]) < 1e-6 * s._supply.sum() * time
    load = _face_loads(s)
    assert load[NT - 1] + load[2 * NT - 1] == pytest.approx(load[2 * NT], rel=2e-3)
    if ncells == 3:
        j0, j1 = NT - 1, 2 * NT - 1
        H = s.z_f - s.z_t
        assert abs(s.z_f[j1] - s.z_f[j0]) < 1e-3
        assert s.b[j1] == pytest.approx(s.b[j0], rel=1e-3)
        assert H[j1] == pytest.approx(H[j0], rel=1e-3)
