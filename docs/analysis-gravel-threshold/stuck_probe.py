"""Where do the runs that do not finish spend their time?
Gravel test river, tapered transport, Xi = 0.01, banks 0.07 yr, the width over a
step as a relaxation (AW, 2026-11-29), each cell's state switched between steps;
the loop of EvolvingChannelSolver._march repeated here so that every failed solve
and every retaken step can be described.
Arguments: floodplain relief [m]; wall-time budget [s]; year from which to log.
Per 5 simulated years: wall time spent in them, parts of steps, failed solves,
steps retaken to a forecast closing, switches of state, the shortest part [yr].
From the logging year on, for each failed solve (at most 60 printed): time, the
part tried [yr], iterations, the residual at the end [m], the row and cell of its
largest entry, and that cell and its neighbors: closed or open, bank height less
the seed's [m], width [m] and its least, share of water over the floodplain, bank
stress over its threshold, rate of change of the width [m/yr].
At the end: failed solves by cell and by row; retaken steps by cell.
Run: PYTHONPATH=../../src python stuck_probe.py 0 250 60"""
import sys, time, collections
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
relief, budget, t_log = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = relief; s._width_relaxed = True
s._velocity_head_factor = float(__import__("os").environ.get("VELOCITY_HEAD", 1.0))      # trial, 2026-11-29
print("share of the velocity head kept in the energy equation: %g" % s._velocity_head_factor)
s._reform = __import__("os").environ.get("REFORM", "0") == "1"                              # trial, 2026-11-29
print("channels that fill: %s" % ("erased, and reformed at the width of balance where a channel can exist" if s._reform else "kept as the seed"))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, Hs, tol = s._n, s._seed_height, 1e-6
print(__doc__)
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree); relief %g m" % relief)
ROW = ("cell", "floodplain", "energy")
closed = np.zeros(n, bool)
fail_cell, fail_row, retake_cell = collections.Counter(), collections.Counter(), collections.Counter()
def describe(j, zt, zf, h, b):
    H = zf - zt; sc = s._section(h, H, b)
    out = []
    for k in (j - 1, j, j + 1):
        if 0 <= k < n:
            tb = c.rho * c.g * h[k] * sc["S_channel"][k] / (1 + c.epsilon) / s._tau_c
            out.append("%d %s H-seed %+.2e b %.2f (least %.2f) phi %.3f bank/c %.3f db/dt %+.1f" % (
                k, "closed" if closed[k] else "open", H[k] - Hs, b[k], s._least_width(H[k:k + 1])[0], sc["phi"][k], tb, sc["dbdt"][k] * YR))
    return " | ".join(out)
t, part, t0, shown = 0.0, 1.0, time.time(), 0
blk = dict(wall=time.time(), parts=0, fails=0, retakes=0, switches=0, shortest=1.0)
year = 0
print("years | wall s | parts | failed solves | retaken to a closing | switches | shortest part")
while year < 2000 and time.time() - t0 < budget:
    left = 1.0; part = min(part, 1.0)
    while left > 1e-12:
        part = min(part, left)
        s._closed_fixed = closed.copy(); H0 = s.z_f - s.z_t
        zt, zf, h, b, ok, norm = s._newton(part * YR, tol, 50)
        if not ok:
            blk["fails"] += 1
            res = s._reduced(zt, zf, h, b, (s.z_t, s.z_f, s.b), part * YR, False)[0]
            if res is not None:
                k = int(np.argmax(np.abs(res))); fail_cell[k % n] += 1; fail_row[ROW[k // n]] += 1
                if t >= t_log and shown < 60:
                    shown += 1
                    print("  fail t %.4f part %.2e its %d norm %.2e in %s of cell %d: %s" % (t, part, s.last_iterations, norm, ROW[k // n], k % n, describe(k % n, zt, zf, h, b)))
            if t >= t_log and __import__("os").environ.get("SCAN") and res is not None:
                # along Newton's step from the last iterate: is the residual smooth?
                from scipy.sparse.linalg import spsolve
                old3 = (s.z_t, s.z_f, s.b)
                r0, b0, J = s._reduced(zt, zf, h, b, old3, part * YR, True)
                step = spsolve(J, -r0); kk = int(np.argmax(np.abs(r0))) % n
                print("  SCAN at t %.4f, part %.2e: residual %.3e m, largest in %s of cell %d; step: z_t %.2e, z_f %.2e, h %.2e m (largest)" % (
                    t, part, np.abs(r0).max(), ROW[int(np.argmax(np.abs(r0))) // n], kk, np.abs(step[:n]).max(), np.abs(step[n:2*n]).max(), np.abs(step[2*n:]).max()))
                print("  fraction of the step | residual norm | widths of cells %d to %d | rate of width change of those cells [m/yr]" % (max(kk - 2, 0), min(kk + 2, n - 1)))
                sl = slice(max(kk - 2, 0), min(kk + 3, n))
                for a in [0.0] + [10.0 ** e for e in range(-10, 1)] + [0.02, 0.05, 0.2, 0.5]:
                    z1, z2, h2 = zt + a * step[:n], zf + a * step[n:2*n], h + a * step[2*n:]
                    if not np.all(h2 > 0): print("   %.0e: a depth not positive" % a); continue
                    rr, bb, _ = s._reduced(z1, z2, h2, b, old3, part * YR, False)
                    if rr is None: print("   %.0e: refused" % a); continue
                    rate = s._section(h2, z2 - z1, bb, only_width=True)["dbdt"] * YR
                    print("   %8.1e | %.6e | %s | %s" % (a, np.abs(rr).max(), " ".join("%7.2f" % x for x in bb[sl]), " ".join("%+9.2e" % x for x in rate[sl])))
                # the solver's Jacobian against differences of the residual, here
                x = np.concatenate([zt, zf, h]); Ja = J.toarray(); Jd = np.full_like(Ja, np.nan)
                for jj in range(3 * n):
                    for e in ((1e-7 if jj < 2 * n else 1e-7 * x[jj]),):
                        x1 = x.copy(); x1[jj] += e; x2 = x.copy(); x2[jj] -= e
                        r1 = s._reduced(x1[:n], x1[n:2*n], x1[2*n:], b, old3, part * YR, False)[0]
                        r2 = s._reduced(x2[:n], x2[n:2*n], x2[2*n:], b, old3, part * YR, False)[0]
                        if r1 is not None and r2 is not None: Jd[:, jj] = (r1 - r2) / (2 * e)
                dd = np.abs(Ja - Jd)
                print("  Jacobian against central differences (step 1e-7): by row block, largest mismatch / largest entry:")
                for bi in range(3):
                    blkd = dd[bi * n:(bi + 1) * n]; i2 = np.unravel_index(np.nanargmax(blkd), blkd.shape)
                    print("    %-10s %.3e / %.3e; worst: row cell %d, column %s of cell %d: solver %+.4e, differences %+.4e" % (
                        ROW[bi], np.nanmax(blkd), np.abs(Ja[bi * n:(bi + 1) * n]).max(), i2[0], ("z_t", "z_f", "h")[i2[1] // n], i2[1] % n, Ja[bi * n + i2[0], i2[1]], Jd[bi * n + i2[0], i2[1]]))
                st2 = np.linalg.solve(np.nan_to_num(Jd), -r0)
                for a in (1e-4, 1e-2, 0.1, 0.5, 1.0):
                    xx = x + a * st2
                    rr = s._reduced(xx[:n], xx[n:2*n], xx[2*n:], b, old3, part * YR, False)[0] if np.all(xx[2*n:] > 0) else None
                    print("    step from the differenced Jacobian, fraction %.0e: residual %s" % (a, "refused" if rr is None else "%.4e" % np.abs(rr).max()))
                sys.exit(0)
            if part > 2.0 ** -24: part *= 0.5; continue
        else:
            H1 = zf - zt; low = ~closed & (H1 < Hs - 1e-9)
            if low.any():
                blk["retakes"] += 1
                for k in np.flatnonzero(low): retake_cell[k] += 1
                frac = float(np.min((H0[low] - Hs) / (H0[low] - H1[low]))); near = low & (H0 - Hs < 1e-4)
                if frac < 1e-6 and near.any(): closed = closed | near
                elif frac < 1e-6: part *= 0.5
                else: part *= 0.98 * frac
                continue
        s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
        H1 = s.z_f - s.z_t; F = s._F_accepted
        newly = ~closed & (H1 - Hs < 1e-4) & (H1 < H0); reopen = closed & (F < 0)
        s._finish_step(); t += part; left -= part
        blk["parts"] += 1; blk["switches"] += int(newly.sum() + reopen.sum()); blk["shortest"] = min(blk["shortest"], part)
        closed = (closed | newly) & ~reopen
        part = min(2.0 * part, 1.0)
    year += 1
    if year % 5 == 0:
        print("%4d-%-4d | %6.1f | %5d | %5d | %5d | %4d | %.1e" % (year - 5, year, time.time() - blk["wall"], blk["parts"], blk["fails"], blk["retakes"], blk["switches"], blk["shortest"]), flush=True)
        blk = dict(wall=time.time(), parts=0, fails=0, retakes=0, switches=0, shortest=1.0)
print("\nstopped at %.2f yr after %.0f s" % (t, time.time() - t0))
print("failed solves by cell of the largest residual:", dict(sorted(fail_cell.items())))
print("failed solves by row:", dict(fail_row))
print("steps retaken to a forecast closing, by cell:", dict(sorted(retake_cell.items())))
