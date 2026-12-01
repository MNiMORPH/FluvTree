"""A node's return to its bank threshold in the sand backwater: one that goes
through (node 82, in the step from 2.75 to 3.00 yr) and the one that sticks (node
83, in the step from 3.25 yr). Run of backwater_threshold_history.py (steps of
0.25 yr). For each of the two steps, Newton's iteration is traced as the solver
does it: per iteration the largest residual [m], its row and node, the damping
taken (1: the full step), and at the returning node and its two neighbors the
bank stress over its threshold and the width [m].
Then, at the iterate where it ends: the solver's Jacobian against central
differences in the columns of nodes 80 to 86 (largest mismatch over the largest
entry, by block of rows, and where); and the residual along Newton's step.
States are saved in backwater_return_states.npz for further probes.
Run: PYTHONPATH=../../src python backwater_return_probe.py"""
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
print(__doc__); n = s._n; saved = {}
for k in range(13):
    s.evolve(1, 0.25 * YR)
    if k + 1 in (11, 13): saved[k + 1] = (s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy())
np.savez("backwater_return_states.npz", Qs=Qs, **{"%s_%d" % (nm, kk): v[i] for kk, v in saved.items() for i, nm in enumerate(("z_t", "z_f", "h", "b"))})
ROW = ("whole cell", "floodplain", "energy")
def ratio(h, H, b):
    q = s._section(h, H, b); return c.rho * c.g * h * q["S"] / (1 + c.epsilon) / c.critical_bank_stress()
def trace(state, node, label, dt=0.25 * YR):
    s.z_t, s.z_f, s.h, s.b = (a.copy() for a in state); s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy()
    old = (s.z_t, s.z_f, s.b); zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True); norm = np.max(np.abs(res))
    print("\n=== %s: step of %.2f yr; nodes %d, %d, %d" % (label, dt / YR, node - 1, node, node + 1))
    print("it   residual     in                 damping | stress/threshold           | width [m]")
    for it in range(50):
        rr = ratio(h, zf - zt, b); k = int(np.argmax(np.abs(res)))
        line = "%2d  %.3e  %-10s node %3d" % (it, norm, ROW[k // n], k % n)
        if norm < 1e-6: print(line + "  converged"); return True, None
        step = spsolve(J, -res); damp, good = 1.0, False
        for _ in range(30):
            z1, z2, h2 = zt + damp * step[:n], zf + damp * step[n:2*n], h + damp * step[2*n:]
            if np.all(h2 > 0) and np.all(z2 - z1 > 0):
                r2, b2, _ = s._reduced(z1, z2, h2, b, old, dt, False)
                if r2 is not None and np.all(np.isfinite(r2)) and np.max(np.abs(r2)) < norm: good = True; break
            damp *= 0.5
        print(line + "  %-8s | %.5f %.5f %.5f | %8.2f %8.2f %8.2f" % ("%.1e" % damp if good else "none", rr[node - 1], rr[node], rr[node + 1], b[node - 1], b[node], b[node + 1]))
        if not good: return False, (zt, zf, h, b, old, dt, res, J)
        zt, zf, h = z1, z2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True); norm = np.max(np.abs(res))
    return False, (zt, zf, h, b, old, dt, res, J)
ok82, _ = trace(saved[11], 82, "the return of node 82 (from the state at 2.75 yr)")
ok83, end = trace(saved[13], 83, "the return of node 83 (from the state at 3.25 yr)")
if end is not None:
    zt, zf, h, b, old, dt, res, J = end; x = np.concatenate([zt, zf, h]); Ja = J.toarray()
    cols = [bi * n + j for bi in range(3) for j in range(80, 87)]; Jd = {}
    for jj in cols:
        e = 1e-6 * (1.0 if jj < 2 * n else x[jj]); xp, xm = x.copy(), x.copy(); xp[jj] += e; xm[jj] -= e
        rp = s._reduced(xp[:n], xp[n:2*n], xp[2*n:], b, old, dt, False)[0]; rm = s._reduced(xm[:n], xm[n:2*n], xm[2*n:], b, old, dt, False)[0]
        Jd[jj] = (rp - rm) / (2 * e)
    print("\nat the iterate where the second trace ends: Jacobian against central differences, columns of nodes 80 to 86")
    for bi in range(3):
        worst = max(((np.max(np.abs(Ja[bi*n:(bi+1)*n, jj] - Jd[jj][bi*n:(bi+1)*n])), jj, int(np.argmax(np.abs(Ja[bi*n:(bi+1)*n, jj] - Jd[jj][bi*n:(bi+1)*n])))) for jj in cols))
        print("   %-10s rows: largest mismatch %.3e (largest entry in these columns %.3e): row node %d, column %s of node %d: solver %+.4e, differences %+.4e" % (
            ROW[bi], worst[0], max(np.abs(Ja[bi*n:(bi+1)*n, jj]).max() for jj in cols), worst[2], ("z_t", "z_f", "h")[worst[1] // n], worst[1] % n, Ja[bi*n + worst[2], worst[1]], Jd[worst[1]][bi*n + worst[2]]))
    step = spsolve(J, -res)
    print("   along Newton's step from there (residual at the start %.4e):" % np.max(np.abs(res)))
    for a in (1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 1.0):
        xx = x + a * step; rr = s._reduced(xx[:n], xx[n:2*n], xx[2*n:], b, old, dt, False)
        rt = ratio(xx[2*n:], xx[n:2*n] - xx[:n], rr[1]) if rr[0] is not None else None
        print("      fraction %.0e: residual %s; node 83 stress/threshold %s, width %s" % (a, "refused" if rr[0] is None else "%.4e" % np.max(np.abs(rr[0])), "-" if rt is None else "%.6f" % rt[83], "-" if rt is None else "%.3f" % rr[1][83]))
