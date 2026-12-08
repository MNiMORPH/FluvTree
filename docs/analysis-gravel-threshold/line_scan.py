"""At a failed solve: is the residual smooth along Newton's direction, and how many
widths does the width equation allow?

Arguments: law (as diagnose.py), index of the failed solve to stop at (0 = first).
The run is that of diagnose.py up to that failed solve. Then, at its last iterate:
(1) the residual norm, the width of the cell with the largest residual, and that
    cell's switches, along the Newton step at 2,001 evenly spaced fractions of the
    step from 0 to the fraction given as third argument (default 1): the largest
    change of the norm between neighboring points over the median change (a jump
    shows as a large ratio), and where the width jumps;
(2) the width equation of that cell at the last iterate: g(b) = (b - b_old) - dt
    db/dt at 4,000 widths from its lower bound to the valley width: sign changes
    (roots), and widening and narrowing rates at each root.
"""
import sys, copy, types
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-threshold-literature')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

law, stop = sys.argv[1], int(sys.argv[2])
top = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
Xi, target, tol, max_iter = 0.01, 1.0, 1e-6, 50
r = RIVERS["gravel"]
name, _, m = law.partition(":")
c = GravelClosure(D=r["c"].D, transport_law=name, **({"taper_exponent": float(m)} if m else {}))
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, float(__import__("os").environ.get("T_W", 1e-6))))
s._floodplain_relief = float(__import__("os").environ.get("FP_RELIEF", 0.0))
print("environment: widening time T_W = %s yr; floodplain relief FP_RELIEF = %g m; seed %.4f m by %.3f m" % (
    __import__("os").environ.get("T_W", "1e-6"), s._floodplain_relief, s._seed_height, s._seed_aspect * s._seed_height))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, D = s._n, c.D
print(__doc__)
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())


def newton(dt):
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    old = (s.z_t, s.z_f, s.b)
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    if res is None: return None
    norm = np.max(np.abs(res)); step = None
    for k in range(max_iter):
        if norm < tol: break
        step = spsolve(J, -res)
        damp, improved = 1.0, False
        for _ in range(30):
            zt2, zf2, h2 = zt + damp * step[:n], zf + damp * step[n:2 * n], h + damp * step[2 * n:]
            if np.all(h2 > 0):
                res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
                if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                    improved = True; break
            damp *= 0.5
        if not improved: break
        zt, zf, h = zt2, zf2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        if res is None: return None
        norm = np.max(np.abs(res))
    return dict(zt=zt, zf=zf, h=h, b=b, res=res, J=J, old=old, ok=norm < tol, norm=norm, its=k)


t, dt, fails = 0.0, target, 0
while True:
    out = newton(dt * YR)
    if out is None or not out["ok"]:
        if fails == stop and out is not None: break
        fails += 1; dt *= 0.5; continue
    s.z_t, s.z_f, s.h, s.b = out["zt"], out["zf"], out["h"], out["b"]
    s._finish_step(); t += dt; dt = min(2 * dt, target)
zt, zf, h, b, res, J, old = (out[k] for k in ("zt", "zf", "h", "b", "res", "J", "old"))
k = int(np.argmax(np.abs(res))) % n
print(f"law {law}; failed solve {stop} at t = {t:.4f} yr, dt = {dt:.3e} yr, after {out['its']} iterations; residual {out['norm']:.3e} m, largest in cell {k}")
step = spsolve(J, -res)
print("\n(1) along the Newton step, fractions 0 to %g:" % top)
f = np.linspace(0.0, top, 2001)
why = {"depth not positive": 0, "no width inside the valley": 0, "energy line rises downstream": 0}
print("  size of the step: largest change of z_t %.3e m (cell %d), of z_f %.3e m (cell %d), of h %.3e m (cell %d)" % (
    np.abs(step[:n]).max(), np.abs(step[:n]).argmax(), np.abs(step[n:2 * n]).max(), np.abs(step[n:2 * n]).argmax(),
    np.abs(step[2 * n:]).max(), np.abs(step[2 * n:]).argmax()))
print("  log-spaced fractions (fraction: norm or why refused):")
for a in 10.0 ** np.arange(-12, 0.5, 1.0):
    z1, z2, h2 = zt + a * step[:n], zf + a * step[n:2 * n], h + a * step[2 * n:]
    if not np.all(h2 > 0): print("    %.0e: depth not positive" % a); continue
    b2 = s._width(h2, z2 - z1, b, old[2], dt * YR)
    if not np.all(np.isfinite(b2)): print("    %.0e: no width inside the valley, cells %s" % (a, np.flatnonzero(~np.isfinite(b2))[:5].tolist())); continue
    r2 = s._system(z1, z2, h2, b2, *old, dt * YR, False)[0]
    if r2 is None:
        sc = s._section(h2, z2 - z1, b2); Sf = s._face_slope(z1, sc)
        print("    %.0e: energy line rises downstream at faces below cells %s" % (a, s._inn[Sf <= 0][:5].tolist())); continue
    print("    %.0e: norm %.6e (at 0: %.6e)" % (a, np.max(np.abs(r2)), np.max(np.abs(res))))
N = np.full(f.size, np.nan); bk = np.full(f.size, np.nan)
closed = np.zeros(f.size, bool); floor = np.zeros(f.size, bool); wet = np.zeros(f.size, bool)
for j, a in enumerate(f):
    z1, z2, h2 = zt + a * step[:n], zf + a * step[n:2 * n], h + a * step[2 * n:]
    if not np.all(h2 > 0): continue
    r2, b2, _ = s._reduced(z1, z2, h2, b, old, dt * YR, False)
    if r2 is None: continue
    N[j], bk[j] = np.max(np.abs(r2)), b2[k]
    H2 = z2 - z1
    closed[j] = r2[n + k] == H2[k] - s._seed_height; floor[j] = b2[k] == s._least_width(H2[k:k + 1])[0]; wet[j] = h2[k] > max(H2[k], 0)
ok = np.isfinite(N)
print("  states refused: %d of %d; residual norm at fraction 0: %.4e; lowest along the line: %.4e at fraction %.4g" % (
    (~ok).sum(), f.size, N[0], np.nanmin(N), f[np.nanargmin(N)]))
dN = np.abs(np.diff(N)); dB = np.abs(np.diff(bk)); good = np.isfinite(dN)
if good.sum() < 3:
    print("  too few accepted states along the line for the rest of (1)")
    dN = dB = None
if dN is not None: print("  change of the norm between neighbors: median %.2e, largest %.2e (ratio %.0f) at fraction %.4g" % (
    np.median(dN[good]), dN[good].max(), dN[good].max() / np.median(dN[good]), f[np.nanargmax(np.where(good, dN, np.nan))]))
if dN is not None: print("  width of cell %d along the line: from %.2f to %.2f m; change between neighbors: median %.2e m, largest %.2e m at fraction %.4g" % (
    k, np.nanmin(bk), np.nanmax(bk), np.nanmedian(dB), np.nanmax(dB), f[np.nanargmax(dB)]))
for nm, x in (("closed", closed), ("floor", floor), ("wet", wet)):
    fl = np.flatnonzero(np.diff(x.astype(int)) != 0)
    print("  switch '%s' of cell %d changes %d times%s" % (nm, k, fl.size, (" (first at fraction %.4g)" % f[fl[0]]) if fl.size else ""))
print("  samples (fraction, norm, width of cell %d):" % k)
for j in range(0, f.size, 200): print("    %.4g  %.6e  %.3f" % (f[j], N[j], bk[j]))

print("\n(2) the width equation of cell %d at the last iterate (h %.4f m, H %.4f m, b_old %.3f m, valley %.0f m):" % (
    k, h[k], (zf - zt)[k], old[2][k], s._Bn[k]))
Hk = (zf - zt)[k]; lo = float(s._least_width(np.array([Hk]))[0])
bb = np.linspace(lo, 0.999 * s._Bn[k], 4000)
one = lambda x: np.full(bb.size, x)
sec = s._section(one(h[k]), one(Hk), bb, Q=one(s._Qn[k]), B=one(s._Bn[k]), rouse=False)
g = (bb - old[2][k]) - dt * YR * sec["dbdt"]
ch = np.flatnonzero(np.sign(g[1:]) != np.sign(g[:-1]))
print("  lower bound %.3f m; g at the bound %.3e m; sign changes (roots): %d" % (lo, g[0], ch.size))
for j in ch:
    print("    root near b = %.3f m: widening %.3e, narrowing %.3e (rates per unit k_w, k_n); channel Shields stress / threshold %.4f; friction slope %.5f" % (
        bb[j], sec["widening"][j], sec["narrowing"][j],
        (h[k] * sec["S"][j] / (c.R * D)) / c.tau_star_c, sec["S"][j]))
print("  the solver's width for this cell at the last iterate: %.3f m" % b[k])
tau = h[k] * sec["S"] / (c.R * D) / c.tau_star_c
print("  channel Shields stress / threshold across those widths: %.4f at the bound, %.4f at the valley; bank at threshold where it is %.4f" % (
    tau[0], tau[-1], 1 + c.epsilon))
