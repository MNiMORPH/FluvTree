"""First steps of the gravel fill case under the standard step with the law
face: each Newton solve (step length, iterations, converged, final residual).
Args: law, rule, kappa, seconds. Run: PYTHONPATH=../../src python lawface_first_step.py wilcock_crowe law 0 40"""
import os, sys, time, warnings, faulthandler
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure
law, rule, kappa, secs = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
faulthandler.dump_traceback_later(secs, exit=True)
warnings.simplefilter("ignore")
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law=law)
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._energy_form, s._face_rule, s._face_kappa = "step", rule, kappa
if os.environ.get("RATIO"): s._face_ratio = os.environ["RATIO"]   # of the law face: power | bounded
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
orig = s._newton; t0 = time.time()
def newton(dt, *a, **k):
    t = time.time(); out = orig(dt, *a, **k)
    print("  solve dt %.4g yr: iterations %d, converged %s, residual %.2e, %.1f s" % (dt / YR, s.last_iterations, out[4], out[5], time.time() - t), flush=True)
    return out
s._newton = newton
for yr in range(1, 4):
    s.evolve(nt=1, dt=YR); print("year %d done at %.0f s, parts %d" % (yr, time.time() - t0, s.last_substeps), flush=True)
