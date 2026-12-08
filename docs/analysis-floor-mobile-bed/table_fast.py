"""
Prototype for B: the floor's table (`_floor_table`) and its use
(`_floor_drop`) with the same arithmetic as the solver's, but with the work
taken over all depths of a scan, all ranges of a bisection and all points of a
quadrature in one call of the section's hydraulics each, and the bisection
stopped where it can no longer move (no midpoint strictly between its two
bounds). Installed on a solver instance by ``install(s)``; ``original(s)``
puts the solver's own back. Used by table_check.py.
"""
import types
import numpy as np
from fluvtree.solvers import evolving_channel as ec


def floor_table(self, Hp, b, mu):
    key = (Hp.tobytes(), b.tobytes(), mu, self._friction_fit, self._Qn.tobytes(),
           self._Bn.tobytes(), self._Ldown.tobytes())
    if getattr(self, "_floor_key", None) == key:
        return self._floor_kept
    n_of = lambda h: sum(self._floor_parts(h, Hp, b)) - mu
    hc = self._critical_depth(self._Qn, b)
    hc = np.where(self._Qn == 0, 1.0, hc)
    grid = hc[None, :] * np.logspace(np.log10(0.05), np.log10(20.0), 241)[:, None]
    below = n_of(grid) < 0.0
    change = below[:-1] != below[1:]
    rank = np.cumsum(change[::-1], axis=0)[::-1]
    cols = np.arange(self._n)
    K = int(rank.max())
    found = []
    if K:
        at = change[None, :, :] & (rank[None, :, :] == np.arange(1, K + 1)[:, None, None])
        has = at.any(axis=1)                                     # (K, nodes)
        j = np.argmax(at, axis=1)
        lo, hi, side = grid[j, cols], grid[j + 1, cols], below[j, cols]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if not np.any((mid > lo) & (mid < hi)):
                break
            same = (n_of(mid) < 0.0) == side
            lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
        found = list(np.where(has, 0.5 * (lo + hi), 0.0))
    found.append(np.where((Hp > grid[0]) & (Hp < grid[-1]), Hp, 0.0))
    edges = -np.sort(-np.array(found).T, axis=1)
    m = edges.shape[1]
    real = edges > 0
    lower = np.concatenate([edges[:, 1:], np.zeros((self._n, 1))], axis=1)
    lower = np.where(lower > 0, lower, 0.5 * edges)
    xg, wg = ec._GAUSS_16
    top = np.where(real, edges, hc[:, None]).T                   # (m, nodes)
    bot = np.where(real, lower, 0.5 * hc[:, None]).T
    E = self._floor_raw(top, Hp, b)[0].T
    unstable = real & (n_of(0.5 * (top + bot)) < 0.0).T
    span = top - bot
    pts = bot[None] + span[None] * 0.5 * (xg[:, None, None] + 1.0)   # (16, m, nodes)
    f = self._floor_parts(pts, Hp, b)[1]
    g = 0
    for q in range(xg.size):                                     # the order of the solver's sum
        g = g + 0.5 * wg[q] * f[q]
    g = (g * span).T
    Eb = self._floor_raw(bot, Hp, b)[0].T
    I = np.where(unstable, mu * span.T - (E - Eb) - g, 0.0)
    D = np.concatenate([np.zeros((self._n, 1)), np.cumsum(I, axis=1)[:, :-1]], axis=1)
    self._floor_key = key
    self._floor_kept = dict(edges=edges, E=E, D=D, unstable=unstable)
    return self._floor_kept


def floor_drop(self, h, E, Hp, b, mu):
    t = self._floor_table(Hp, b, mu)
    above = (t["edges"] > h[:, None]).sum(axis=1)
    inside = above > 0
    rows, k = np.arange(self._n), np.maximum(above - 1, 0)
    top = t["edges"][rows, k]
    D = np.where(inside, t["D"][rows, k], 0.0)
    under = inside & t["unstable"][rows, k]
    if np.any(under):
        span = np.where(under, top - h, 0.0)
        xg, wg = ec._GAUSS_16
        f = self._floor_parts(h[None] + span[None] * 0.5 * (xg[:, None] + 1.0), Hp, b)[1]
        g = 0
        for q in range(xg.size):
            g = g + 0.5 * wg[q] * f[q]
        g = g * span
        D = D + np.where(under, mu * span - (t["E"][rows, k] - E) - g, 0.0)
    return D, under


def install(s):
    s._floor_table = types.MethodType(floor_table, s)
    s._floor_drop = types.MethodType(floor_drop, s)
    s._floor_key = None


def original(s):
    for k in ("_floor_table", "_floor_drop"):
        s.__dict__.pop(k, None)
    s._floor_key = None


def roots_illinois(n_of, lo, hi, flo, fhi, tol=1e-14, steps=60):
    """Every root of ``n_of`` bracketed by (lo, hi) with values (flo, fhi) of
    opposite signs (arrays alike), by the Illinois form of regula falsi with
    the bracket kept: to a bracket of ``tol`` of its upper bound. Returns the
    middle of the last bracket and the number of steps."""
    side = np.zeros(lo.shape, int)                    # 1: lo moved last, -1: hi moved last
    k = 0
    for k in range(1, steps + 1):
        open_ = hi - lo > tol * hi
        if not open_.any():
            break
        with np.errstate(divide="ignore", invalid="ignore"):
            x = hi - fhi * (hi - lo) / (fhi - flo)
        mid = 0.5 * (lo + hi)
        x = np.where(np.isfinite(x) & (x > lo) & (x < hi), x, mid)
        x = np.where(open_, x, lo)
        fx = n_of(x)
        with_lo = (np.sign(fx) == np.sign(flo)) & open_
        with_hi = ~with_lo & open_
        zero = (fx == 0) & open_
        # the side that stays a second time has its value halved
        fhi = np.where(with_lo & (side == 1), 0.5 * fhi, fhi)
        flo = np.where(with_hi & (side == -1), 0.5 * flo, flo)
        lo, flo = np.where(with_lo, x, lo), np.where(with_lo, fx, flo)
        hi, fhi = np.where(with_hi, x, hi), np.where(with_hi, fx, fhi)
        lo, hi = np.where(zero, x, lo), np.where(zero, x, hi)
        side = np.where(with_lo, 1, np.where(with_hi, -1, side))
    return 0.5 * (lo + hi), k


def floor_table_illinois(self, Hp, b, mu):
    """floor_table with the bisection replaced by roots_illinois."""
    key = (Hp.tobytes(), b.tobytes(), mu, self._friction_fit, self._Qn.tobytes(),
           self._Bn.tobytes(), self._Ldown.tobytes())
    if getattr(self, "_floor_key", None) == key:
        return self._floor_kept
    n_of = lambda h: sum(self._floor_parts(h, Hp, b)) - mu
    hc = self._critical_depth(self._Qn, b)
    hc = np.where(self._Qn == 0, 1.0, hc)
    grid = hc[None, :] * np.logspace(np.log10(0.05), np.log10(20.0), 241)[:, None]
    ng = n_of(grid)
    below = ng < 0.0
    change = below[:-1] != below[1:]
    rank = np.cumsum(change[::-1], axis=0)[::-1]
    cols = np.arange(self._n)
    K = int(rank.max())
    found = []
    self._illinois_steps = 0
    if K:
        at = change[None, :, :] & (rank[None, :, :] == np.arange(1, K + 1)[:, None, None])
        has = at.any(axis=1)
        j = np.argmax(at, axis=1)
        lo, hi = grid[j, cols], grid[j + 1, cols]
        flo, fhi = ng[j, cols], ng[j + 1, cols]
        flo = np.where(has, flo, -1.0)                 # no range: a bracket that closes at once
        fhi = np.where(has, fhi, 1.0)
        root, self._illinois_steps = roots_illinois(n_of, lo, hi, flo, fhi)
        found = list(np.where(has, root, 0.0))
    found.append(np.where((Hp > grid[0]) & (Hp < grid[-1]), Hp, 0.0))
    edges = -np.sort(-np.array(found).T, axis=1)
    real = edges > 0
    lower = np.concatenate([edges[:, 1:], np.zeros((self._n, 1))], axis=1)
    lower = np.where(lower > 0, lower, 0.5 * edges)
    xg, wg = ec._GAUSS_16
    top = np.where(real, edges, hc[:, None]).T
    bot = np.where(real, lower, 0.5 * hc[:, None]).T
    E = self._floor_raw(top, Hp, b)[0].T
    unstable = real & (n_of(0.5 * (top + bot)) < 0.0).T
    span = top - bot
    pts = bot[None] + span[None] * 0.5 * (xg[:, None, None] + 1.0)
    f = self._floor_parts(pts, Hp, b)[1]
    g = 0
    for q in range(xg.size):
        g = g + 0.5 * wg[q] * f[q]
    g = (g * span).T
    Eb = self._floor_raw(bot, Hp, b)[0].T
    I = np.where(unstable, mu * span.T - (E - Eb) - g, 0.0)
    D = np.concatenate([np.zeros((self._n, 1)), np.cumsum(I, axis=1)[:, :-1]], axis=1)
    self._floor_key = key
    self._floor_kept = dict(edges=edges, E=E, D=D, unstable=unstable)
    return self._floor_kept
