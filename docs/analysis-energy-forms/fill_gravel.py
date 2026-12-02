"""The gravel fill case of analysis-gravel-threshold/relaxed_vs_rate.py (tapered
Wong and Parker, Xi 0.01, banks 0.07 yr, supply twice the initial load, steps
of 1 yr to 2,000 yr; the exchange as a relaxation, flat floodplain) for one
energy form and face rule: years reached in the budget, parts of steps,
closings, failed solves.
Arguments: energy form; face rule; kappa (of upwind2); budget [s]
(environment LIMITER of upwind2, AU the upstream weight of "centers", LAW the
gravel transport law, default wong_parker_tapered; REFUSE: trial states with a
negative face load are refused, and the least load printed is then that of the
states not refused).
Run: PYTHONPATH=../../src python fill_gravel.py step upwind2 -1 240"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
form, rule, kappa, budget = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
mode, relief = "%s %s %g" % (form, rule, kappa), 0.0
r = RIVERS["gravel"]; import os
law = os.environ.get("LAW", "wong_parker_tapered"); c = GravelClosure(D=0.03, transport_law=law)
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._energy_form, s._face_rule, s._face_kappa = form, rule, kappa
import os
if os.environ.get("LIMITER"): s._face_limiter = os.environ["LIMITER"]; mode += " " + s._face_limiter
if os.environ.get("AU"): s._face_upwind = float(os.environ["AU"]); mode += " a_u %g" % s._face_upwind
if os.environ.get("RATIO"): s._face_ratio = os.environ["RATIO"]   # of the law face: power | bounded
if os.environ.get("LOGFACE"):   # the three-cell slope on logarithms of the loads; negative trial loads not refused
    s._face_log, s._refuse_negative_loads = True, False
if os.environ.get("LOGFLOOR"): s._face_log_floor = float(os.environ["LOGFLOOR"])
low = [np.inf]; faces = s._faces
def watched(*a, **k):
    out = faces(*a, **k); low[0] = min(low[0], float(np.min(out[0]["Qc"] + out[0]["Qf"]))); return out
s._faces = watched
if os.environ.get("REFUSE"):   # trial: a trial state with a negative face load is refused, as one with a rising energy line is
    mode += " refusing"; system = s._system; refused = [0]
    def guarded(*a, **k):
        low_before = low[0]; low[0] = np.inf; out = system(*a, **k); bad = low[0] < 0
        if bad: refused[0] += 1
        low[0] = low_before if bad else min(low_before, low[0])
        return (None, out[1], None) if bad and out[0] is not None else out
    s._system = guarded
kept = [np.inf]                # the same at the states that were accepted
def at_state():
    H = s.z_f - s.z_t; q = s._section(s.h, H, s.b); f = faces(s.h, H, s.b, q, s._face_slope(s.z_t, q))[0]
    kept[0] = min(kept[0], float(np.min(f["Qc"] + f["Qf"])))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
fails = [0]; orig = s._newton
def newton(*a, **k):
    out = orig(*a, **k)
    if not out[4]: fails[0] += 1
    return out
s._newton = newton
t0, parts, events, yr = time.time(), 0, 0, 0
warnings.simplefilter("ignore")
while yr < 2000 and time.time() - t0 < budget:
    s.evolve(nt=1, dt=YR); yr += 1; at_state(); parts += s.last_substeps; events += s.last_events
    if yr in (5, 10, 20, 40, 60, 80, 100, 150, 300, 1000) or (os.environ.get("EVERY") and yr > int(os.environ["EVERY"])):
        H = s.z_f - s.z_t
        print("  %s: %4d yr at %4.0f s: parts %d, closings %d, failed solves %d; head b %.2f H %.4f; cells closed %d; least load at a face in any trial state %.3e" % (mode, yr, time.time() - t0, parts, events, fails[0], s.b[0], H[0], int(s._closed.sum()), low[0]), flush=True)
print("%s, law %s: %d yr in %.0f s; parts %d; closings %d; failed solves %d; least load at a face [m3/s]: in any trial state %.3e, at the end of any step %.3e; head floodplain %.3f m" % (mode, law, yr, time.time() - t0, parts, events, fails[0], low[0], kept[0], s.z_f[0]))
