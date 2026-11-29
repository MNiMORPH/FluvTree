"""Longer runs of a confluence at realistic bank speeds, defaults of the dynamic
solver. Two equal tributaries join a trunk; supply at each head `factor` x the
load of the solver's own initial tributary channel.
  sand:   tributaries Q 6,000 m3/s in 10-km valleys, trunk 12,000 in 20 km; 31 and
          70 nodes at 2 km; slope 1.5e-4; Xi 0.1; banks 0.07 yr.
  gravel: tributaries Q 50 m3/s in 250-m valleys, trunk 100 in 500 m; 31 and 70
          nodes at 1 km; slope 0.005; tapered law; Xi 0.01; banks 0.07 yr.
Arguments: river; factor; step [yr]; years; wall budget [s].
Printed at five times and the end: years; wall s and model yr per wall s; parts;
solves not converged; erased and formed; cells without a channel; budget error
over the throughput (supply x time); head rise [m]; largest difference between
the two tributaries' floodplains [m] (they are alike, so it should be zero); the
loads of the two tributary faces at the junction and of the trunk's first face.
Run: PYTHONPATH=../../src python confluence_runs.py gravel 2 1 500 200"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
name, factor, dt_yr, years, wall = sys.argv[1], *[float(a) for a in sys.argv[2:6]]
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
print(__doc__); print("river %s; factor %g; supply per head %.6g m3/s; Xi %g; step %g yr; initial widths: tributary %.2f m, trunk %.2f m" % (name, factor, Qs, Xi, dt_yr, s.b[0], s.b[2 * nT]))
def outflow():
    q = s._section(s.h, s.z_f - s.z_t, s.b); return float(q["Qc"][s._out] + q["Qf"][s._out])
budget = [0.0]; fin = s._finish_step
def finished():
    fin(); budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - outflow())
s._finish_step = finished
v0, zf0 = s.stored_volume(), s.z_f.copy(); nt = int(round(years / dt_yr)); marks = set(int(round(nt * k / 5.0)) for k in range(1, 6))
parts = er = bo = unc = 0; t0 = time.time(); k = 0
def report(tag):
    H = s.z_f - s.z_t; q = s._section(s.h, H, s.b); fa, _ = s._faces(s.h, H, s.b, q, s._face_slope(s.z_t, q)); L = fa["Qc"] + fa["Qf"]; el = time.time() - t0
    cl = np.flatnonzero(s._closed) if s._closed is not None else []
    print("%s %6.0f yr | %4.0f s, %6.2f yr/s | parts %d (%d steps) | not converged %d | erased %d formed %d | no channel: %s | budget/throughput %.1e | head rise %.3f m | tributaries differ %.1e m | junction loads %.5g + %.5g -> %.5g" % (
        tag, k * dt_yr, el, k * dt_yr / max(el, 1e-9), parts, k, unc, er, bo, list(cl) if len(cl) <= 8 else "%d cells" % len(cl),
        abs(s.stored_volume() - v0 - budget[0]) / (s._supply.sum() * max(k, 1) * dt_yr * YR), s.z_f[0] - zf0[0],
        np.max(np.abs(s.z_f[:nT] - s.z_f[nT:2 * nT])), L[nT - 1], L[2 * nT - 1], L[2 * nT]), flush=True)
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    while k < nt and time.time() - t0 < wall:
        s.evolve(1, dt_yr * YR); k += 1; parts += s.last_substeps; er += s.last_erased; bo += s.last_births
        unc = sum("did not converge" in str(x.message) for x in w)
        if k in marks: report("at ")
report("END" if k == nt else "BUDGET SPENT")
