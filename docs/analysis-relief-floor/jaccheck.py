"""
The Jacobian of the coupled system with the relief floor on, against one-sided
differences (docs/analysis-relief-floor/NOTES.md).

    python docs/analysis-relief-floor/jaccheck.py [S]

Case E's 3-cell variant (S default 0.05 m, b_r = 20 S), its stripped cells put at the
floor. One stripped cell j (node 2 NT - 2) is moved to three states by its thalweg
alone: ON the floor (u = (H - s) - F <= -eps: the row is H - s), NEAR it (|u| < eps:
inside the rounded band), AWAY (u >= eps: the row is F, the floodplain's balance);
eps = 0.01 S, F the floodplain's balance of the state (``_last_F``). At each, the
columns of the Jacobian of `_reduced` for cell j's z_t, z_f and h (all rows) are
compared with forward and backward differences over steps of 1e-5, 1e-6, 1e-7 m.

Printed columns, per state and column:
  u/eps     (H - s - F) / eps at cell j
  w_a       the floor's share of cell j's floodplain row (0 off the floor, 1 on it)
  J[R_f]    the analytic entry, row R_f of cell j
  fd[R_f]   forward difference of that entry at the step
  bd[R_f]   backward difference
  maxrel    the largest |analytic - forward| over every row of the column, over
            max |forward| of the column
"""
import functools
import os
import sys
import warnings

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import numpy as np                                             # noqa: E402

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS  # noqa: E402
import test_dynamic_confluence as T                            # noqa: E402

YR = 3.15576e7


def u_of(s, zt, zf, h, b, old, dt, j, s_r):
    with np.errstate(all="ignore"):
        s._reduced(zt, zf, h, b.copy(), old, dt, False)
    return (zf[j] - zt[j] - s_r) - s._last_F[j]


def main():
    s_r = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
    T.EvolvingChannelSolver = functools.partial(ECS, floodplain_relief=s_r)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = T._twin_tributaries_one_without_a_channel(3)
        s._relief_floor = True
        s._take_state()
        s._lift_to_floor()
        s._closed_fixed = s._closed.copy()
    n, j = s._n, 2 * T.NT - 2
    eps = s._relief_floor_band * s_r
    # a short part (1e-4 yr), and the floodplain at its start 5 mm lower than now.
    # (Tried in order to put the three states at H > s: F stays near -0.01 m, since
    # with b = 1 m the exchange's relaxation is fast and phi small, so F0, which
    # carries z_f_old, enters F scaled by phi. The states are on, near and away
    # from the floor in u = (H - s) - F, which is what the row reads.)
    dt = 1e-4 * YR
    old = (s.z_t.copy(), s.z_f.copy() - 0.005, s.b.copy())
    zt0, zf0, h0, b0 = s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy()
    print("case E, 3 cells, s = %g m, b_r = %g m, eps = %g m, dt = %g yr, cell j = %d"
          % (s_r, s._floor_width(), eps, dt / YR, j))

    def state_at(target):
        """The thalweg of cell j moved until u / eps = target (bisection)."""
        lo, hi = -2.0, 2.0                 # shifts of z_t [m]
        f = lambda d: u_of(s, np.where(np.arange(n) == j, zt0 + d, zt0), zf0, h0, b0,
                           old, dt, j, s_r) / eps - target
        flo, fhi = f(lo), f(hi)
        if np.sign(flo) == np.sign(fhi):
            raise RuntimeError("no bracket: %g %g" % (flo, fhi))
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            fm = f(mid)
            if np.sign(fm) == np.sign(flo):
                lo, flo = mid, fm
            else:
                hi = mid
        zt = zt0.copy()
        zt[j] += 0.5 * (lo + hi)
        return zt

    worst = 0.0
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        for name, target in (("ON", -3.0), ("NEAR", 0.3), ("AWAY", 3.0)):
            zt = state_at(target)
            zf, h = zf0.copy(), h0.copy()
            res, b, J = s._reduced(zt, zf, h, b0.copy(), old, dt, True)
            J = J.toarray()
            u = (zf[j] - zt[j] - s_r) - s._last_F[j]
            w_a = float(np.clip(0.5 - u / (2 * eps), 0, 1)) if abs(u) < eps else float(u < 0)
            print("\n%s: H - s = %.4e m, F = %.4e m, u/eps = %.3f, w_a = %.3f"
                  % (name, zf[j] - zt[j] - s_r, s._last_F[j], u / eps, w_a))
            for cname, c in (("z_t", j), ("z_f", n + j), ("h", 2 * n + j)):
                for step in (1e-5, 1e-6, 1e-7):
                    fb = []
                    for sgn in (1, -1):
                        x = [zt.copy(), zf.copy(), h.copy()]
                        x[c // n][j] += sgn * step
                        rr = s._reduced(x[0], x[1], x[2], b.copy(), old, dt, False)[0]
                        fb.append((rr - res) / (sgn * step))
                    col = J[:, c]
                    rel = np.max(np.abs(col - fb[0])) / max(np.max(np.abs(fb[0])), 1e-300)
                    print("  col %-3s step %.0e  J[R_f] % .6e  fd % .6e  bd % .6e  maxrel %.2e"
                          % (cname, step, col[n + j], fb[0][n + j], fb[1][n + j], rel))
                    if step == 1e-6:
                        worst = max(worst, rel)
    print("\nlargest maxrel at step 1e-6 over the three states and columns: %.2e" % worst)


if __name__ == "__main__":
    main()
