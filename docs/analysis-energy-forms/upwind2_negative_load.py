"""Where the three-cell face (kappa -1, no limiter) first gives a negative
load in the gravel fill case (fill_gravel.py): the cells' own loads around
that face, their bank heights, and which cells have no channel.
Run: PYTHONPATH=../../src python upwind2_negative_load.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); print(__doc__)
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._energy_form, s._face_rule, s._face_kappa = "step", "upwind2", -1.0
sec0 = s._section(s.h, s.z_f - s.z_t, s.b); s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
found = []; faces = s._faces
def watched(h, H, b, q, Sf, d=None):
    out = faces(h, H, b, q, Sf, d); f = out[0]["Qc"] + out[0]["Qf"]
    if f.min() < 0 and len(found) < 3:
        j = int(f.argmin()); w = slice(max(j - 2, 0), j + 3); cl = s._closed_fixed if s._closed_fixed is not None else np.zeros(s._n, bool)
        found.append(1); print("\nyear %d: face below cell %d, load %.3e m3/s" % (yr, j, f[j]))
        print("  cells", list(range(w.start, w.stop))); print("  own loads Qc + Qf:", np.array2string((q["Qc"] + q["Qf"])[w], precision=5))
        print("  Qc:", np.array2string(q["Qc"][w], precision=5), " Qf:", np.array2string(q["Qf"][w], precision=5))
        print("  bank height:", np.array2string(H[w], precision=3), " depth:", np.array2string(h[w], precision=3), " without a channel:", cl[w])
    return out
s._faces = watched
for yr in range(1, 12):
    s.evolve(1, YR)
    if len(found) >= 3: break
