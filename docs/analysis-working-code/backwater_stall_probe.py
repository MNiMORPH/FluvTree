"""Where and why the sand backwater stalls. Sand river, Xi 0.1, banks 0.07 yr,
steady supply, water level at base level 3 m above the valley floor there; two
steps of 5 yr (they converge), then the third is looked at.
1. The state after 10 yr at nodes 80 to 96: bank height H, depth h, depth over the
   floodplain h - H, width b, share of water over the floodplain, friction slope
   over the starting bed slope, Froude number of the mean flow, dE/dh (change of
   specific energy per depth; negative means the section is past critical in the
   compound sense), and the rate of change of the width [m/yr].
2. One solve of the third step at a part of 0.01 yr: iterations, residual, the
   node and row of the largest residual; the solver's Jacobian against central
   differences at the state it ended in (largest mismatch over largest entry, by
   block of rows, with the node and column of the worst); and the residual along
   Newton's step from that state (fractions 1e-6 to 1).
   (The state at 10 yr turned out not to be the stalled one: parts of 0.01 and
   1 yr converge there. So the run is taken on in steps of 0.25 yr until a step
   meets ten failed solves, and that state is the one examined, with the bank
   stress over its threshold and the widening and narrowing rates [m/yr].)
4. The same solve with (a) the widths frozen; (c) the width by its root; (d) the
   banks tapered below their threshold (bank_taper_exponent = 12): converged or
   not.
Run: PYTHONPATH=../../src python backwater_stall_probe.py"""
import sys, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
r = RIVERS["sand"]; c = r["c"]; X = r["X"]
def network(Qs):
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(1e-6), c, Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
s = EvolvingChannelSolver(network(Qs), c, Xi=0.1, k_w=k_w, water_level=3.0)
print(__doc__)
s.evolve(2, 5 * YR); n = s._n
H = s.z_f - s.z_t; q = s._section(s.h, H, s.b); q2 = s._section(s.h * (1 + 1e-7), H, s.b)
A = s.b * s.h + (s._Bn - s.b) * q["y"]; top = np.where(q["y"] > 0, s._Bn, s.b)
Fr = (s._Qn / A) / np.sqrt(c.g * A / top); dE = (q2["E"] - q["E"]) / (1e-7 * s.h)
print("\n1. state at 10 yr\nnode   H      h     h-H      b      phi   S_f/S0   Fr    dE/dh   db/dt[m/yr]")
for j in range(80, 97):
    print("%3d  %.3f  %.3f  %+.3f  %7.1f  %.3f  %.4f  %.3f  %+.3f  %+.2f" % (j, H[j], s.h[j], s.h[j] - H[j], s.b[j], q["phi"][j], q["S"][j] / r["S0"], Fr[j], dE[j], q["dbdt"][j] * YR))
ROW = ("whole cell", "floodplain", "energy")
def one_solve(label, dt=0.01 * YR, detail=False):
    s._closed = np.zeros(n, bool) if s._closed is None else s._closed; s._closed_fixed = s._closed.copy()
    zt, zf, h, b, ok, norm = s._newton(dt, 1e-6, 50)
    old = (s.z_t, s.z_f, s.b)
    res, b2, J = s._reduced(zt, zf, h, b, old, dt, True)
    k = int(np.argmax(np.abs(res)))
    print("%s: %s, %d iterations, residual %.2e m, largest in %s of node %d" % (label, "converged" if ok else "FAILED", s.last_iterations, norm, ROW[k // n], k % n))
    if not detail or ok: return
    x = np.concatenate([zt, zf, h]); Ja = J.toarray(); Jd = np.zeros_like(Ja)
    for jj in list(range(78, 98)) + list(range(n + 78, n + 98)) + list(range(2 * n + 78, 2 * n + 98)):
        e = 1e-6 * (1.0 if jj < 2 * n else x[jj]); xp, xm = x.copy(), x.copy(); xp[jj] += e; xm[jj] -= e
        rp = s._reduced(xp[:n], xp[n:2*n], xp[2*n:], b, old, dt, False)[0]; rm = s._reduced(xm[:n], xm[n:2*n], xm[2*n:], b, old, dt, False)[0]
        Jd[:, jj] = (rp - rm) / (2 * e) if rp is not None and rm is not None else np.nan
    cols = list(range(78, 98)) + list(range(n + 78, n + 98)) + list(range(2 * n + 78, 2 * n + 98))
    for bi in range(3):
        d = np.abs(Ja[bi * n:(bi + 1) * n][:, cols] - Jd[bi * n:(bi + 1) * n][:, cols]); i2 = np.unravel_index(np.nanargmax(d), d.shape); cc = cols[i2[1]]
        print("   Jacobian, %s rows: largest mismatch %.3e against largest entry %.3e; worst at row node %d, column %s of node %d (solver %+.4e, differences %+.4e)" % (
            ROW[bi], np.nanmax(d), np.abs(Ja[bi * n:(bi + 1) * n][:, cols]).max(), i2[0], ("z_t", "z_f", "h")[cc // n], cc % n, Ja[bi * n + i2[0], cc], Jd[bi * n + i2[0], cc]))
    step = spsolve(J, -res)
    for a in (1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.0):
        xx = x + a * step
        rr = s._reduced(xx[:n], xx[n:2*n], xx[2*n:], b, old, dt, False)[0] if np.all(xx[2*n:] > 0) else None
        print("   along Newton's step, fraction %.0e: residual %s (at the start %.4e)" % (a, "refused" if rr is None else "%.4e" % np.max(np.abs(rr)), np.max(np.abs(res))))
print("\n2. on from 10 yr in steps of 0.25 yr until a step meets ten failed solves")
class Stuck(Exception): pass
inner = s._newton; fails = [0]
def guarded(dt, tol, mi):
    out = inner(dt, tol, mi)
    if not out[4]:
        fails[0] += 1
        if fails[0] >= 10: raise Stuck
    return out
s._newton = guarded; t = 10.0
try:
    for k in range(200):
        fails[0] = 0; s.evolve(1, 0.25 * YR); t += 0.25
        if s.last_substeps > 1: print("   to %.2f yr: %d parts" % (t, s.last_substeps))
except Stuck:
    print("   stuck in the step after %.2f yr (state: the last accepted part within it)" % t)
s._newton = inner
H = s.z_f - s.z_t; q = s._section(s.h, H, s.b)
tau_ratio = c.rho * c.g * s.h * q["S"] / (1 + c.epsilon) / c.critical_bank_stress()
print("node   H      h     h-H      b      phi   bank stress / threshold   widening   narrowing   db/dt[m/yr]")
for j in range(74, 97):
    print("%3d  %.3f  %.3f  %+.3f  %7.1f  %.3f  %.5f  %.3e  %.3e  %+.2f" % (j, H[j], s.h[j], s.h[j] - H[j], s.b[j], q["phi"][j], tau_ratio[j], s.k_w * q["widening"][j] * YR, s.k_n * q["narrowing"][j] * YR, q["dbdt"][j] * YR))
print("\n3. one solve from that state, a part of 1e-4 yr")
one_solve("as the solver stands", dt=1e-4 * YR, detail=True)
print("\n4. variants of that solve")
keep = s._width
s._width = lambda h, H, b, b_old, dt: b_old.copy(); one_solve("(a) widths frozen", dt=1e-4 * YR); s._width = keep
s._width_relaxed = False; one_solve("(c) width by its root", dt=1e-4 * YR); s._width_relaxed = True
s.bank_taper_exponent = 12.0; one_solve("(d) banks tapered below their threshold (exponent 12)", dt=1e-4 * YR); s.bank_taper_exponent = None
np.savez("backwater_stall_state.npz", z_t=s.z_t, z_f=s.z_f, h=s.h, b=s.b, Qs=Qs)      # the sticking state, for other probes
print("\n5. the width that each cell is heading for (the relaxation's target: the width after 1e6 yr at this depth and bank height), at the sticking state")
print("   also with the depth 0.1 % shallower and 0.1 % deeper; the least width (twice the bank height); and the time to narrow from the present width to the target at the present rate [yr]")
H = s.z_f - s.z_t; q = s._section(s.h, H, s.b, only_width=True)
T = [s._width_relaxation(s.h * f, H, s.b, 1e6 * YR) for f in (1.0, 0.999, 1.001)]
print("node    b now   target   target(h-0.1%)  target(h+0.1%)  least   rate[m/yr]  time to target [yr]")
for j in range(78, 97):
    rate = q["dbdt"][j] * YR
    print("%3d  %8.1f %8.1f   %8.1f        %8.1f      %6.1f  %+8.2f   %s" % (j, s.b[j], T[0][j], T[1][j], T[2][j], 2 * H[j], rate, "%.3g" % ((T[0][j] - s.b[j]) / rate) if rate != 0 else "-"))
print("cells without a channel: %s; channels erased so far in the run: none reported by the solver's counters in the last step (%d)" % (np.flatnonzero(s._closed).tolist(), s.last_erased))
print("\n6. the width law across widths, at the depth and bank height of the sticking state, for nodes 93 to 96")
print("   for each node, at widths from twice the bank height to the valley's: rate of change of width G [m/yr], bank stress over its threshold, widening and narrowing [m/yr], share of water over the floodplain")
H = s.z_f - s.z_t
for j in (93, 94, 95, 96):
    bs = np.concatenate([np.exp(np.linspace(np.log(2 * H[j]), np.log(0.999 * s._Bn[j]), 22)), [s.b[j]]]); bs.sort(); o = np.ones_like(bs)
    q = s._section(s.h[j] * o, H[j] * o, bs, Q=s._Qn[j] * o, B=s._Bn[j] * o)
    ratio = c.rho * c.g * s.h[j] * q["S"] / (1 + c.epsilon) / c.critical_bank_stress()
    print("node %d: depth %.3f m, bank %.3f m, width now %.1f m, depth over the floodplain %.3f m" % (j, s.h[j], H[j], s.b[j], s.h[j] - H[j]))
    for k in range(bs.size):
        print("   b %8.1f%s G %+10.2f  stress/threshold %.4f  widening %9.2f  narrowing %9.2f  phi %.3f" % (
            bs[k], " <" if bs[k] == s.b[j] else "  ", q["dbdt"][k] * YR, ratio[k], s.k_w * q["widening"][k] * YR, s.k_n * q["narrowing"][k] * YR, q["phi"][k]))
    g = q["dbdt"]; sign = np.flatnonzero(np.sign(g[1:]) != np.sign(g[:-1]))
    print("   sign of G changes between widths: %s" % ["%.1f and %.1f" % (bs[i], bs[i + 1]) for i in sign])
