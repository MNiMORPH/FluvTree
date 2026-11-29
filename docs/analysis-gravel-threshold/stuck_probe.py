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
