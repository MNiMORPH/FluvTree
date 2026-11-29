"""What arrives in, and leaves, the notch of a closed cell?
Gravel test river, tapered transport, Xi = 0.01, banks 0.07 yr, flat floodplain,
supply twice the initial channel's load; the solver's own stepping to 80 yr, then
quarter-year steps to 82 yr (cell 3 is closed from 79.57 to 81.56 yr in
flicker_probe_output.txt). At each time, for every closed cell and the cell above
it: the loads [m3/s] crossing its upstream and downstream faces in the channel and
over the floodplain, what the arrival rule moves sideways inside the cell, and the
exchange by migration; and F, the floodplain's balance over the step (the cell
reopens where F < 0).
Run: PYTHONPATH=../../src python notch_budget.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__)
warnings.simplefilter("ignore")
s.evolve(nt=80, dt=YR)
def budget(t):
    H = s.z_f - s.z_t
    sec = s._section(s.h, H, s.b)
    sf, _ = s._faces(s.h, H, s.b, sec, s._face_slope(s.z_t, sec))
    a = s._arriving(sf, sec["share"])
    up = np.full(s._n, -1); up[s._fd[s._inner]] = s._fu[s._inner]
    print("t = %.2f yr; supply %.5f m3/s; cells closed: %s" % (t, s._supply.sum(), np.flatnonzero(s._closed).tolist()))
    for j in np.flatnonzero(s._closed):
        for k in (up[j], j):
            if k < 0: continue
            ch_in = a["Q_in"][k] - a["Qf_in"][k]; fp_in = a["Qf_in"][k]
            ku = up[k]
            face_c = sf["Qc"][ku] if ku >= 0 else np.nan; face_f = sf["Qf"][ku] if ku >= 0 else np.nan
            print("  cell %2d (%s; width %6.2f m, bank %.3f m, depth %.3f m, water over floodplain %.3f):" % (
                k, "closed" if s._closed[k] else "open", s.b[k], H[k], s.h[k], sec["phi"][k]))
            print("     crossing the face above: channel %.3e, floodplain %.3e; arriving after sideways transfer: channel %.3e, floodplain %.3e" % (face_c, face_f, ch_in, fp_in))
            print("     crossing the face below: channel %.3e, floodplain %.3e; exchange channel to floodplain %.3e" % (sf["Qc"][k], sf["Qf"][k], sec["X"][k] * s._Lcell[k]))
            print("     channel: in less out %+.3e; floodplain: in less out %+.3e; whole cell %+.3e m3/s%s" % (
                ch_in - sf["Qc"][k] - sec["X"][k] * s._Lcell[k], fp_in - sf["Qf"][k] + sec["X"][k] * s._Lcell[k],
                a["Q_in"][k] - sf["Qc"][k] - sf["Qf"][k], ("; F over the last step %+.3e m" % s._F_accepted[k]) if s._closed[k] else ""))
t = 80.0
budget(t)
for _ in range(8):
    s.evolve(nt=1, dt=0.25 * YR); t += 0.25
    budget(t)
