"""Trial: Newton's iteration in the unknowns (mean elevation of the valley floor,
cross-sectional area of the channel below the floodplain, flow depth) in place of
(thalweg, floodplain, flow depth).  (AW, 2026-11-28: "Give it a try".)

  mean = (b z_t + (B - b) z_f) / B,   A = b (z_f - z_t)
  z_f = mean + A / B,   z_t = z_f - A / b,   b on its width equation at H = A / b

The equations, the bounds and the tolerance are the solver's. Only the iteration
differs: the step is solved for in the new unknowns (the solver's Jacobian times
the derivative of the old unknowns with respect to the new, the width following),
and a shortened step is a state on the curve of constant-fraction changes in the
new unknowns. To first order the two iterations take the same step; they differ in
where a full or shortened step lands.

The run is that of widening_taper.py: gravel test river, tapered transport law,
Xi = 0.01, seed from Manning's n at 20:1, 1-yr target step halved on a failed solve,
supply twice the initial channel's load.
Arguments: "area" or "plain" (the solver's own iteration); widening time of the
banks [yr]; wall-time budget [s].
"""
import sys, time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

mode, T_w, budget = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
Xi, target, t_end, tol, max_iter = 0.01, 1.0, 2000.0, 1e-6, 50
r = RIVERS["gravel"]
c = GravelClosure(D=r["c"].D, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, T_w))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, B = s._n, s._Bn
print(__doc__.strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())
print("iteration: %s; widening time %g yr; seed %.4f m by %.3f m; supply %.6g m3/s" % (
    mode, T_w, s._seed_height, s._seed_aspect * s._seed_height, s._supply.sum()))


def width_area(h, A, b, b_old, dt):
    """The solver's _width (same bracketing and iteration), with the bank height
    following the width at a given area: the root in b of (b - b_old) - dt db/dt at
    H = A / b. The least width is that of the solver at H = A / b:
    max(sqrt(2 A), seed width)."""
    floor = np.maximum(np.sqrt(2.0 * np.maximum(A, 0.0)), s._seed_aspect * s._seed_height)
    w = 1.0 / (1.0 + dt * s.intermittency * 1.2 * s.k_w * s._tau_c / b_old)
    g = lambda x: w * ((x - b_old) - dt * s._section(h, A / x, x, rouse=False)["dbdt"])
    b = np.clip(b, floor, (1.0 - 1e-12) * B)
    gb = g(b); lo, hi = b.copy(), b.copy(); glo, ghi = gb.copy(), gb.copy()
    for _ in range(60):
        up, down = ghi < 0, (glo > 0) & (lo > floor)
        if not (up.any() or down.any()): break
        hi = np.where(up, np.minimum(2.0 * hi, (1.0 - 1e-12) * B), hi)
        lo = np.where(down, np.maximum(0.5 * lo, floor), lo)
        ghi, glo = np.where(up, g(hi), ghi), np.where(down, g(lo), glo)
    at_floor = glo > 0
    b, gb = np.where(at_floor, floor, b), np.where(at_floor, 0.0, gb)
    bad = (ghi < 0) & ~at_floor
    for _ in range(100):
        done = (np.abs(gb) < 1e-12) | (hi - lo < 1e-14 * b) | bad | at_floor
        if done.all(): break
        db = 1e-7 * b
        slope = (g(b + db) - gb) / db
        with np.errstate(divide="ignore", invalid="ignore"):
            trial = b - gb / slope
        inside = np.isfinite(trial) & (trial > lo) & (trial < hi)
        trial = np.where(inside, trial, 0.5 * (lo + hi))
        b = np.where(done, b, trial)
        gb = np.where(done, gb, g(b))
        below = gb < 0
        lo, hi = np.where(below & ~done, b, lo), np.where(~below & ~done, b, hi)
    return np.where(bad, np.nan, b)


def to_old(zbar, A, h, b, old, dt):
    """(z_t, z_f, b) of the state (mean, area, depth), the width on its equation
    at H = A / b."""
    zf = zbar + A / B
    b = width_area(h, A, b, old[2], dt)
    if not np.all(np.isfinite(b)): return None
    return zf - A / b, zf, b


def newton_area(dt):
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    old = (s.z_t, s.z_f, s.b)
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    if res is None: return zt, zf, h, s.b.copy(), False, np.inf
    norm = np.max(np.abs(res)); I = np.arange(n)
    for k in range(max_iter):
        if norm < tol: break
        H = zf - zt; A = b * H; zbar = zf - A / B
        d = s._section_with_partials(h, H, b, old[2], dt)[1]
        beta, gamma = d["H"]["b"], d["h"]["b"]                 # db/dH, db/dh
        den = 1.0 + A * beta / b ** 2
        dH_dA, dH_dh = (1.0 / b) / den, -(A * gamma / b ** 2) / den
        # columns: d(z_t, z_f, h) / d(mean, A, h)
        rows = np.concatenate([I, n + I, I, n + I, I, 2 * n + I])
        cols = np.concatenate([I, I, n + I, n + I, 2 * n + I, 2 * n + I])
        vals = np.concatenate([np.ones(n), np.ones(n), 1.0 / B - dH_dA, 1.0 / B, -dH_dh, np.ones(n)])
        T = sparse.csc_matrix((vals, (rows, cols)), shape=(3 * n, 3 * n))
        step = spsolve((J @ T).tocsc(), -res)
        if not np.all(np.isfinite(step)): break
        damp, improved = 1.0, False
        for _ in range(30):
            A2, h2 = A + damp * step[n:2 * n], h + damp * step[2 * n:]
            if np.all(h2 > 0) and np.all(A2 > 0):
                st = to_old(zbar + damp * step[:n], A2, h2, b, old, dt)
                if st is not None:
                    res2, b2, _ = s._reduced(st[0], st[1], h2, st[2], old, dt, False)
                    if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                        improved = True; break
            damp *= 0.5
        if not improved: break
        zt, zf, h = st[0], st[1], h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        if res is None: return zt, zf, h, b2, False, np.inf
        norm = np.max(np.abs(res))
        s.last_iterations = k + 1
    return zt, zf, h, b, norm < tol, norm


solve = newton_area if mode == "area" else (lambda dt: s._newton(dt, tol, max_iter))
t, dt, t0, steps, fails, first, its, fail_t = 0.0, target, time.time(), 0, 0, None, [], []
status = "reached the end"
while t < t_end * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    zt, zf, h, b, ok, norm = solve(dt * YR)
    if not ok:
        fails += 1; fail_t.append(t); first = t if first is None else first; dt *= 0.5
        if dt < target / 2 ** 20: status = "no step down to %.2e yr converges" % dt; break
        continue
    its.append(s.last_iterations)
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
    s._finish_step(); t += dt; steps += 1
    dt = min(2.0 * dt, target, t_end - t) if t < t_end else dt
H = s.z_f - s.z_t
print("%s at %.3f yr after %d steps and %d failed solves, %.0f s; first failed solve at %s" % (
    status, t, steps, fails, time.time() - t0, "none" if first is None else "%.3f yr" % first))
print("failed solves by time: before 1 yr %d, 1 to 10 yr %d, 10 to 100 yr %d, after 100 yr %d" % tuple(
    int(((np.array(fail_t) >= a) & (np.array(fail_t) < b_)).sum()) for a, b_ in ((0, 1), (1, 10), (10, 100), (100, 1e9))))
print("iterations of the solves that converged: median %.0f, 90th percentile %.0f, most %d" % (
    np.median(its), np.percentile(its, 90), max(its)))
print("end: narrowest channel %.2f m; cells with bank within 1 mm of the seed's %d; mean bank height %.3f m" % (
    s.b.min(), int((H <= s._seed_height + 1e-3).sum()), H.mean()))
