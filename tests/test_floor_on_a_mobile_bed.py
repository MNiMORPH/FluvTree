"""
The stability floor (``stability_floor``) where the bed, the banks and the
width move: its table (``_floor_table``) is built again for every section the
solve meets, at every Newton iterate and in every column of the Jacobian
(docs/analysis-floor-mobile-bed/NOTES.md).

What each test reads is what the method sets:
- the number of calls of the section's hydraulics (``_floor_raw``) that one
  build of the table makes, which is its cost, and the table's values against
  the table built depth by depth, range by range and point by point, with
  each bound by 60 steps of bisection (the table as it was built before
  2026-12-05): the bounds to 1e-10 of themselves (the bisection finds a sign
  change of n, whose differences carry a noise of about 1e-11 of n), E and D
  to 1e-10 m, which ranges have n < mu exactly;
- the floor's D of ``_floor_drop``, and its calls of the hydraulics,
  against the same arithmetic point by point, to the bit.
"""

import warnings

import numpy as np
import pytest

import fluvtree.solvers.evolving_channel as ec
import mixed_regime_cases as C


_HC = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
# in-bank Froude 1.3, banks 1.5 hc, valley 2000 m: two ranges of depth with
# n < mu, below critical depth in bank and just above the banks
# (docs/analysis-two-bands/after_fix.py, case 1)
TWO = C.Case("two", "", ((0.0, C.slope_for_froude(1.3)),), H=1.5 * _HC, B=2000.0)


def _solver(name, dx, form="plain"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s, x = C.solver(TWO if name == "two" else C.CASES[name], dx)
    s._energy_floor, s._friction_fit = 0.1, 10.0 / 3.0
    s.hydraulics_form = form
    return s


def _table_by_rows(s, Hp, b, mu):
    """The table of ``_floor_table`` taken one depth of the scan, one range of
    the bisection and one point of the quadrature at a time, with 60 steps of
    bisection (the solver's table at 6b1a714)."""
    n_of = lambda h: sum(s._floor_parts(h, Hp, b)) - mu
    hc = s._critical_depth(s._Qn, b)
    hc = np.where(s._Qn == 0, 1.0, hc)
    grid = hc[None, :] * np.logspace(np.log10(0.05), np.log10(20.0), 241)[:, None]
    below = np.array([n_of(row) for row in grid]) < 0.0
    change = below[:-1] != below[1:]
    rank = np.cumsum(change[::-1], axis=0)[::-1]
    cols = np.arange(s._n)
    found = []
    for k in range(1, int(rank.max()) + 1):
        at = change & (rank == k)
        has = at.any(axis=0)
        j = np.argmax(at, axis=0)
        lo, hi, side = grid[j, cols], grid[j + 1, cols], below[j, cols]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            same = (n_of(mid) < 0.0) == side
            lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
        found.append(np.where(has, 0.5 * (lo + hi), 0.0))
    found.append(np.where((Hp > grid[0]) & (Hp < grid[-1]), Hp, 0.0))
    edges = -np.sort(-np.array(found).T, axis=1)
    m = edges.shape[1]
    real = edges > 0
    lower = np.concatenate([edges[:, 1:], np.zeros((s._n, 1))], axis=1)
    lower = np.where(lower > 0, lower, 0.5 * edges)
    E = np.zeros_like(edges)
    unstable = np.zeros(edges.shape, bool)
    I = np.zeros_like(edges)
    xg, wg = ec._GAUSS_16
    for k in range(m):
        top = np.where(real[:, k], edges[:, k], hc)
        bot = np.where(real[:, k], lower[:, k], 0.5 * hc)
        E[:, k] = s._floor_raw(top, Hp, b)[0]
        unstable[:, k] = real[:, k] & (n_of(0.5 * (top + bot)) < 0.0)
        span = top - bot
        g = sum(0.5 * w * s._floor_parts(bot + span * 0.5 * (xq + 1.0), Hp, b)[1]
                for xq, w in zip(xg, wg)) * span
        I[:, k] = np.where(unstable[:, k], mu * span - (E[:, k] - s._floor_raw(bot, Hp, b)[0]) - g, 0.0)
    D = np.concatenate([np.zeros((s._n, 1)), np.cumsum(I, axis=1)[:, :-1]], axis=1)
    return dict(edges=edges, E=E, D=D, unstable=unstable)


# a supercritical reach on 10-m nodes (one range of n < mu), and a channel
# with a floodplain (two ranges)
CASES = [("U_Fr1.3", 10.0, "plain"), ("U_Fr1.3", 10.0, "scaled"), ("two", 10.0, "plain")]


@pytest.mark.parametrize("name, dx, form", CASES)
def test_one_build_of_the_floor_table_takes_its_depths_together_and_keeps_its_values(name, dx, form):
    s = _solver(name, dx, form)
    Hp, b = np.maximum(s.z_f - s.z_t, 0.0), s.b.copy()
    calls = [0]
    raw = s._floor_raw

    def counted(*a):
        calls[0] += 1
        return raw(*a)
    s._floor_raw = counted
    s._floor_key = None
    t = s._floor_table(Hp, b, 0.1)
    built = calls[0]
    del s._floor_raw
    ref = _table_by_rows(s, Hp, b, 0.1)
    assert t["unstable"].any()                                     # the floor acts here
    assert t["unstable"].sum(axis=1).max() == (2 if name == "two" else 1)
    assert np.array_equal(t["unstable"], ref["unstable"])
    assert np.all(np.abs(t["edges"] - ref["edges"]) <= 1e-10 * ref["edges"])
    assert np.max(np.abs(t["E"] - ref["E"])) < 1e-10 and np.max(np.abs(t["D"] - ref["D"])) < 1e-10
    # by rows: 482 calls for the scan, 120 for each range's bisection and 36
    # for each bound's quadrature (measured 830 for one range, 1142 for two);
    # together, with every range's bisection at once: 104; with regula falsi
    # in the place of bisection: 30 to 42
    assert built < 60


@pytest.mark.parametrize("name, dx, form", CASES)
def test_the_floors_drop_at_a_depth_is_its_quadrature_point_by_point(name, dx, form):
    s = _solver(name, dx, form)
    Hp, b = np.maximum(s.z_f - s.z_t, 0.0), s.b.copy()
    t = s._floor_table(Hp, b, 0.1)
    xg, wg = ec._GAUSS_16
    acts = False
    for f in (0.7, 1.0, 1.3):
        h = f * s.h
        E = s._floor_raw(h, Hp, b)[0]
        calls = [0]
        raw = s._floor_raw

        def counted(*a):
            calls[0] += 1
            return raw(*a)
        s._floor_raw = counted
        D, under = s._floor_drop(h, E, Hp, b, 0.1)             # the table is kept
        del s._floor_raw
        acts = acts or under.any()
        # point by point: 32 calls where the floor acts; the 16 points together: 2
        assert calls[0] <= 2
        # the same, point by point
        above = (t["edges"] > h[:, None]).sum(axis=1)
        rows, k = np.arange(s._n), np.maximum(above - 1, 0)
        top = t["edges"][rows, k]
        span = np.where(under, top - h, 0.0)
        g = sum(0.5 * w * s._floor_parts(h + span * 0.5 * (xq + 1.0), Hp, b)[1]
                for xq, w in zip(xg, wg)) * span
        ref = np.where(above > 0, t["D"][rows, k], 0.0) + np.where(
            under, 0.1 * span - (t["E"][rows, k] - E) - g, 0.0)
        assert np.array_equal(D, ref)
    assert acts


def test_at_no_discharge_the_floors_drop_is_zero_and_computes_nothing_undefined():
    # a node with no discharge has depth zero; the floor acts at the nodes
    # beside it. The quadrature of the drop must not divide by that depth
    # (its points there are discarded, but a 0 / 0 is still made)
    s = _solver("U_Fr1.3", 10.0)
    Q = np.full(s._n, float(C.Q0))
    Q[:10] = 0.0                                       # the head dry
    s.network.set_segment_field(0, "Q", Q)
    s._take_reach()
    h = np.where(Q == 0, 0.0, s.h)
    H = s.z_f - s.z_t
    with np.errstate(all="raise", under="ignore"):
        sec = s._section(h, H, s.b)
        D, under = s._floor_drop(h, s._floor_raw(h, np.maximum(H, 0.0), s.b)[0],
                                 np.maximum(H, 0.0), s.b, 0.1)
    assert under[Q > 0].all() and not under[Q == 0].any()       # the floor acts beside them
    assert np.all(D[Q == 0] == 0.0) and np.all(sec["E"][Q == 0] == 0.0)
