"""The sand backwater on 5-yr steps (case bw5 of forms_matrix.py) under the blend
form, a line per step: years, parts, wall s, least energy slope between two
nodes over the bed slope and the node above that face, cells without a channel,
erased and formed in the step. Arguments: blend weight; face rule; a_u; years.
Run: PYTHONPATH=../../src python blend_bw5.py 1 section 0.5 100"""
import sys, time, warnings, faulthandler
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); faulthandler.dump_traceback_later(float(sys.argv[5]) if len(sys.argv) > 5 else 150, exit=True)
wb, rule, au, years = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
r = RIVERS["sand"]; X = r["X"]
def network(Qs):
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, 0.07); first = EvolvingChannelSolver(network(1e-6), r["c"], Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
s = EvolvingChannelSolver(network(Qs), r["c"], Xi=0.1, k_w=k_w, water_level=3.0)
s._energy_form, s._energy_blend, s._face_rule, s._face_upwind = ("blend" if wb > 0 else "step" if wb < 0 else "centered"), abs(wb), rule, au
print(__doc__); t0 = time.time()
for k in range(int(round(years / 5))):
    s.evolve(1, 5 * YR); q = s._section(s.h, s.z_f - s.z_t, s.b); Sf = s._face_slope(s.z_t, q); j = int(np.argmin(Sf))
    cl = np.flatnonzero(s._closed) if s._closed is not None else []
    print("%5.0f yr | parts %3d | %4.0f s | least slope / S0 %.4f below node %d | no channel %s | erased %d formed %d | shortest part %.2e yr" % ((k + 1) * 5, s.last_substeps, time.time() - t0, Sf[j] / r["S0"], int(s._inn[j]), list(map(int, cl)), s.last_erased, s.last_births, min(s.last_substep_lengths) / YR), flush=True)
