"""A tributary with no channel where it meets the trunk. Confluence of
confluence_runs.py (two equal tributaries; sand: Xi 0.1; gravel: tapered law, Xi
0.01; banks 0.07 yr; solver defaults). Before the run, the channels of tributary 1
are taken away by hand over its last `ncells` cells (all 31 with ncells = 31):
thalweg and floodplain put at their mean over the valley (bed material kept), the
water surface kept, the cells marked as having no channel. Tributary 0 and the
trunk keep theirs. Supply at each head: factor x the initial tributary load.
Arguments: river; factor; ncells; step [yr]; years; wall budget [s].
Printed at five times and the end: years; wall s; parts; solves not converged;
channels erased and formed so far; how many cells of tributary 1 have no channel,
and whether its last cell (at the junction) has one; budget error over the
throughput; loads of the two tributary faces at the junction and of the trunk's
first face [m3/s]; floodplain of the last cell of tributary 1 less that of
tributary 0 [m]; bank height and width of the last cell of each tributary.
Run: PYTHONPATH=../../src python channelless_tributary.py sand 1 31 5 1000 120"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
name, factor, ncells, dt_yr, years, wall = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), *[float(a) for a in sys.argv[4:7]]
if name == "sand":
    c, QT, BT, S, dx, Xi = RIVERS["sand"]["c"], 6000.0, 10000.0, 1.5e-4, 2e3, 0.1
else:
    c, QT, BT, S, dx, Xi = GravelClosure(D=0.03, transport_law="wong_parker_tapered"), 50.0, 250.0, 0.005, 1e3, 0.01
XT = np.arange(0.0, 30 * dx + 1.0, dx); XM = np.arange(30.5 * dx, 100 * dx + 1.0, dx); XM_BL = XM[-1] + dx; nT = XT.size
def network(Qs):
    zm = S * (XM_BL - XM); zt = zm[0] + S * (XM[0] - XT)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()], z=[zt.copy(), zt.copy(), zm.copy()],
                         Q=[np.full(nT, QT)] * 2 + [np.full(XM.size, 2 * QT)], B=[np.full(nT, BT)] * 2 + [np.full(XM.size, 2 * BT)],
                         S0=S, x_bl=XM_BL, z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(dict(c=c, Q=QT, S0=S), 0.07)
first = EvolvingChannelSolver(network(1e-6), c, Xi=Xi, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = factor * float((sec["Qc"] + sec["Qf"])[0])
s = EvolvingChannelSolver(network(Qs), c, Xi=Xi, k_w=k_w)
gone = np.zeros(s._n, bool); gone[2 * nT - ncells:2 * nT] = True
mean = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn; surface = s.z_t + s.h
s.z_t, s.z_f = np.where(gone, mean, s.z_t), np.where(gone, mean, s.z_f)
s.h = np.where(gone, np.maximum(surface - mean, 1e-3), s.h); s._closed = gone.copy()
print(__doc__); print("river %s; factor %g; no channel in the last %d cells of tributary 1; supply per head %.6g m3/s; step %g yr" % (name, factor, ncells, Qs, dt_yr))
def outflow():
    q = s._section(s.h, s.z_f - s.z_t, s.b); return float(q["Qc"][s._out] + q["Qf"][s._out])
budget = [0.0]; fin = s._finish_step
def finished():
    fin(); budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - outflow())
s._finish_step = finished
v0 = s.stored_volume(); nt = int(round(years / dt_yr)); marks = set(int(round(nt * k / 5.0)) for k in range(1, 6))
parts = er = bo = unc = 0; t0 = time.time(); k = 0; j0, j1 = nT - 1, 2 * nT - 1
def report(tag):
    H = s.z_f - s.z_t; q = s._section(s.h, H, s.b); fa, _ = s._faces(s.h, H, s.b, q, s._face_slope(s.z_t, q)); L = fa["Qc"] + fa["Qf"]
    print("%s %6.0f yr | %4.0f s | parts %d (%d steps) | not converged %d | erased %d formed %d | tributary 1: %d cells without a channel, junction cell %s | budget/throughput %.1e | junction loads %.5g + %.5g -> %.5g | floodplain, trib 1 less trib 0 at the junction %+.4f m | bank %.3f, %.3f m; width %.1f, %.1f m" % (
        tag, k * dt_yr, time.time() - t0, parts, k, unc, er, bo, int(s._closed[nT:2 * nT].sum()), "has none" if s._closed[j1] else "has one",
        abs(s.stored_volume() - v0 - budget[0]) / (s._supply.sum() * max(k, 1) * dt_yr * YR), L[j0], L[j1], L[2 * nT],
        s.z_f[j1] - s.z_f[j0], H[j0], H[j1], s.b[j0], s.b[j1]), flush=True)
report("start")
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    while k < nt and time.time() - t0 < wall:
        s.evolve(1, dt_yr * YR); k += 1; parts += s.last_substeps; er += s.last_erased; bo += s.last_births
        unc = sum("did not converge" in str(x.message) for x in w)
        if k in marks: report("at ")
report("END" if k == nt else "BUDGET SPENT")
