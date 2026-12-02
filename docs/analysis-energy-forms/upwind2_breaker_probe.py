"""The small-step run (sand, supply x 2, Xi 1, banks 1e-6 yr, steps of 0.1 yr)
under the standard step with the three-cell face and a given limiter, stopped
after 40 s: parts and solves per step, and where it stopped.
Run: PYTHONPATH=../../src python upwind2_breaker_probe.py bounded"""
import sys, warnings, signal
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); r = RIVERS["sand"]
s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
s._energy_form, s._face_rule, s._face_limiter = "step", "upwind2", sys.argv[1]
if len(sys.argv) > 2: s._face_limiter_eps = float(sys.argv[2])
log = []; orig = s._newton
def newton(*a, **k):
    out = orig(*a, **k); log.append(bool(out[4])); return out
s._newton = newton
adv = s._advance; lens = []
def advance(dt, *a, **k):
    lens.append(dt / YR); return adv(dt, *a, **k)
s._advance = advance
def stop(*a): raise TimeoutError
signal.signal(signal.SIGALRM, stop); signal.alarm(40)
try:
    for k in range(14):
        s.evolve(1, 0.1 * YR); print("step", k, "parts", s.last_substeps, "solves", len(log), "failed", log.count(False)); log.clear(); lens.clear()
except TimeoutError:
    print("stopped: solves", len(log), "failed", log.count(False), "; last part lengths tried [yr]:", ["%.2e" % v for v in lens[-8:]])
    q = s._section(s.h, s.z_f - s.z_t, s.b); c = q["Qc"] + q["Qf"]
    print("load of cells 0..8:", np.array2string(c[:9], precision=6)); print("differences of the load, cells 0..8:", np.array2string(np.diff(c[:10]), precision=2))
    print("sign changes of the load's difference along the reach:", int(np.sum(np.diff(np.sign(np.diff(c))) != 0)))
