"""The sand backwater (as case bw5 of forms_matrix.py: steps of 5 yr) for a
variant, with the profile printed at the given years: per node from 80 to 100,
thalweg, floodplain, water surface, energy line [m], width [m], bank height [m],
share of the water over the floodplain, and the drop of the energy line to the
node below [m]; and the bed-material budget error over the throughput.
Arguments: form, blend weight, friction weight, face rule, upstream weight, years
(environment KAPPA, LIMITER: of the three-cell face, upwind2).
Run: PYTHONPATH=../../src python backwater_profile.py step 1 0.5 centers 0.5 500"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
form, wb, psi, rule, au, years = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), float(sys.argv[6])
r = RIVERS["sand"]; X = r["X"]
def network(Qs):
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, 0.07); first = EvolvingChannelSolver(network(1e-6), r["c"], Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
s = EvolvingChannelSolver(network(Qs), r["c"], Xi=0.1, k_w=k_w, water_level=3.0)
s._energy_form, s._energy_blend, s._friction_weight, s._face_rule, s._face_upwind = form, wb, psi, rule, au
import os; s._allow_rising_energy = bool(os.environ.get("ALLOW_RISING"))
if os.environ.get("KAPPA"): s._face_kappa = float(os.environ["KAPPA"])
if os.environ.get("LIMITER"): s._face_limiter = os.environ["LIMITER"]
if os.environ.get("RATIO"): s._face_ratio = os.environ["RATIO"]   # of the law face: power | bounded
if os.environ.get("LOGFACE"):   # the three-cell slope on logarithms of the loads; negative trial loads not refused
    s._face_log, s._refuse_negative_loads = True, False
if os.environ.get("LOGFLOOR"): s._face_log_floor = float(os.environ["LOGFLOOR"])
print(__doc__); print("variant: %s w %g psi %g faces %s a_u %g kappa %g limiter %s" % (form, wb, psi, rule, au, s._face_kappa, s._face_limiter))
budget = [0.0]; fin = s._finish_step
def finished():
    fin(); a, b_ = s.boundary_fluxes(); budget[0] += s.last_substep_lengths[-1] * (a - b_)
s._finish_step = finished; v0 = s.stored_volume(); t0 = time.time(); parts = er = bo = 0
for k in range(int(round(years / 5))):
    s.evolve(1, 5 * YR); parts += s.last_substeps; er += s.last_erased; bo += s.last_births
q = s._section(s.h, s.z_f - s.z_t, s.b); lev = s.z_t + q["E"]; cl = s._closed if s._closed is not None else np.zeros(s._n, bool)
print("%g yr in %.0f s; parts %d; erased %d, formed %d; without a channel: %s; budget error / throughput %.1e" % (years, time.time() - t0, parts, er, bo, list(map(int, np.flatnonzero(cl))), abs(s.stored_volume() - v0 - budget[0]) / (Qs * years * YR)))
print("node  thalweg  floodplain  water   energy   width   bank   phi   drop of energy line")
for j in range(80, 101):
    print("%3d  %8.3f  %8.3f  %7.3f  %7.3f  %7.1f  %5.2f  %.2f  %s" % (j, s.z_t[j], s.z_f[j], s.z_t[j] + s.h[j], lev[j], s.b[j], (s.z_f - s.z_t)[j], q["phi"][j], "%.4f" % (lev[j] - lev[j + 1]) if j < 100 else ""))
