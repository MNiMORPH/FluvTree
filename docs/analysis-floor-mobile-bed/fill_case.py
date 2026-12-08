"""
A2, the gravel fill case (docs/analysis-outside-lessons/fill_trial.py, with
the river of test_dynamic_against_base.py and this checkout's solver): gravel
D 30 mm, Q 100 m3/s, S0 0.005, 101 nodes 1 km apart, Xi 0.01, banks of a
widening time of 0.07 yr, supply twice the initial load of the head node
(channel and floodplain), steps of 1 yr, under an option set.
Arguments: transport law; years; budget [s]; option set ("none", "floor",
"fit", "both": stability_floor 0.1 and/or friction_fit 10/3).
Printed: the years reached, wall time [s], parts of steps, failed solves
(Newton solves that did not reach the tolerance; the part is then shortened)
with the count at 5, 10, 20, 40 yr, closings (erased and formed channels),
the head's floodplain elevation [m], and solves accepted unconverged; or the
exception that stopped the run.
Run: PYTHONPATH=src:tests python docs/analysis-floor-mobile-bed/fill_case.py wong_parker_tapered 20 600 both
"""
import sys, time, warnings
import numpy as np
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_dynamic_against_base import RIVERS, YR, net, k_w_for_widening_time

law, years, budget, opt = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
OPTS = {"none": {}, "floor": dict(stability_floor=0.1), "fit": dict(friction_fit=10.0 / 3.0),
        "both": dict(stability_floor=0.1, friction_fit=10.0 / 3.0)}
r = dict(RIVERS["gravel"])
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law=law), Xi=0.01,
                          k_w=k_w_for_widening_time(r, 0.07), **OPTS[opt])
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
fails = [0]
orig = s._newton


def newton(*a, **k):
    out = orig(*a, **k)
    fails[0] += int(not out[4])
    return out


s._newton = newton
t0, parts, events, yr, marks, note = time.time(), 0, 0, 0, [], ""
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    try:
        while yr < years and time.time() - t0 < budget:
            s.evolve(1, YR)
            parts += s.last_substeps
            events += s.last_events
            yr += 1
            if yr in (5, 10, 20, 40):
                marks.append("%d yr: %d" % (yr, fails[0]))
    except Exception as e:                       # noqa: BLE001 (recorded)
        note = "; stopped: %s: %s" % (type(e).__name__, str(e)[:100])
loose = sum("under-converged" in str(w.message) for w in caught)
print("%s; %s: %d yr in %.0f s; parts %d; failed solves %d (%s); closings %d; head floodplain %.4f m; "
      "accepted unconverged %d%s" % (law, opt, yr, time.time() - t0, parts, fails[0], ", ".join(marks),
                                     events, s.z_f[0], loose, note), flush=True)
