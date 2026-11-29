"""First look at a confluence in the dynamic-channel solver (defaults: no seed,
capacity rule, width relaxed, flat floodplain). Sand river of the tests: two equal
tributaries (Q 6,000 m3/s each, 31 nodes at 2 km, valley BT) join a trunk
(Q 12,000 m3/s, 70 nodes at 2 km, valley BM) with a 1-km gap at the junction;
slope 1.5e-4 everywhere at the start; base level 2 km below the last node.
Supply at each head: `factor` x the closure's load of a tributary at that slope
(the network's Q_s_0, the same for the base model).
Case "grlp": Xi = 1, banks of widening time 1e-6 yr; "real": Xi = 0.1, 0.07 yr.
Steps of 25 yr x 40 (1,000 yr); base model (FiniteVolumeSolver) in the same parts.
Printed: parts, warnings, budget (change of stored bed material against the sum
over parts of (supply - outflow) x time, as a fraction of the larger of the change
and 1e-6 of the stored volume above the lowest bed), erased and formed; then at
the last tributary node, the first trunk node and the head: channel width, bank
height, depth, floodplain elevation less the base model's bed; the largest such
difference over all nodes; and what crosses the junction: the two tributary faces'
loads and the trunk's first face's load [m3/s].
Run: PYTHONPATH=../../src python first_look.py grlp 1"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
case, factor = sys.argv[1], float(sys.argv[2])
BT, BM = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (10000.0, 20000.0)
SAND = RIVERS["sand"]["c"]; QT, QM, S = 6000.0, 12000.0, 1.5e-4
XT = np.arange(0.0, 60e3 + 1.0, 2e3); XM = np.arange(61e3, 200e3 + 1.0, 2e3); XM_BL = XM[-1] + 2e3
def network():
    zm = S * (XM_BL - XM); zt = zm[0] + S * (XM[0] - XT)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()], Q=[np.full(XT.size, QT)] * 2 + [np.full(XM.size, QM)],
                         B=[np.full(XT.size, BT)] * 2 + [np.full(XM.size, BM)], S0=S, x_bl=XM_BL, z_bl=0.0,
                         Q_s_0=factor * float(SAND.sediment_discharge(QT, S)))
Xi, Tw = (1.0, 1e-6) if case == "grlp" else (0.1, 0.07)
r1 = dict(c=SAND, Q=QT, S0=S)
rn, rb = network(), network()
s = EvolvingChannelSolver(rn, SAND, Xi=Xi, k_w=k_w_for_widening_time(r1, Tw)); fv = FiniteVolumeSolver(rb, SAND)
print(__doc__); print("case %s; supply factor %g; valleys %g and %g m; Xi %g; widening time %g yr; supply per head %.5f m3/s (solver holds %s)" % (
    case, factor, BT, BM, Xi, Tw, rn.graph.graph["Q_s_0"], np.round(s._supply[s._supply > 0], 5).tolist()))
nT = XT.size; jT, jM = nT - 1, 2 * nT
print("initial: tributary width %.1f m, bank %.3f m; trunk width %.1f m, bank %.3f m" % (s.b[0], (s.z_f - s.z_t)[0], s.b[jM], (s.z_f - s.z_t)[jM]))
budget = [0.0]; fin = s._finish_step
def outflow():
    sec = s._section(s.h, s.z_f - s.z_t, s.b); return float(sec["Qc"][s._out] + sec["Qf"][s._out])
def finished():
    fin(); budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - outflow())
s._finish_step = finished
v0 = s.stored_volume(); parts = er = bo = 0; t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    for k in range(40):
        s.evolve(1, 25 * YR); parts += s.last_substeps; er += s.last_erased; bo += s.last_births
        for p in s.last_substep_lengths:
            fv._zold2 = None; fv.evolve(nt=1, dt=p, step_control=False)
    msgs = sorted(set(str(x.message)[:60] for x in w))
dv = s.stored_volume() - v0
zb = np.concatenate([rb.get_segment_field(i, "z") for i in rb.segment_ids]); H = s.z_f - s.z_t
sec = s._section(s.h, H, s.b); fa, _ = s._faces(s.h, H, s.b, sec, s._face_slope(s.z_t, sec))
print("parts %d for 40 steps; %.0f s; warnings: %s; erased %d formed %d; outflow/supply %.4f" % (parts, time.time() - t0, msgs, er, bo, outflow() / s._supply.sum()))
print("budget: change %.6e m3, sum %.6e m3, difference/scale %.2e" % (dv, budget[0], abs(dv - budget[0]) / max(abs(dv), 1e-6 * s.stored_volume())))
for name, j in (("head of tributary 0", 0), ("last node of tributary 0", jT), ("last node of tributary 1", 2 * nT - 1), ("first node of the trunk", jM), ("second node of the trunk", jM + 1)):
    print("%-26s width %8.2f m  bank %.3f m  depth %.3f m  floodplain - base %+.4f m" % (name, s.b[j], H[j], s.h[j], s.z_f[j] - zb[j]))
print("largest |floodplain - base| %.4f m at node %d" % (np.max(np.abs(s.z_f - zb)), int(np.argmax(np.abs(s.z_f - zb)))))
print("loads through the junction: tributary faces %.5f + %.5f = %.5f; trunk's first face %.5f m3/s" % (
    (fa["Qc"] + fa["Qf"])[jT], (fa["Qc"] + fa["Qf"])[2 * nT - 1], (fa["Qc"] + fa["Qf"])[jT] + (fa["Qc"] + fa["Qf"])[2 * nT - 1], (fa["Qc"] + fa["Qf"])[jM]))
