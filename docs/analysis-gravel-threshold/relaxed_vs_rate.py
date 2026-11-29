"""The gravel fill case (flat floodplain or FP_RELIEF, banks 0.07 yr, switch on)
with the exchange as a relaxation and as a rate: years reached in the budget,
parts of steps, closings, failed solves.
Arguments: "relaxed" or "rate"; floodplain relief [m]; budget [s]."""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
mode, relief, budget = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = relief; s._exchange_relaxed = mode == "relaxed"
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
    s.evolve(nt=1, dt=YR); yr += 1; parts += s.last_substeps; events += s.last_events
    if yr in (5, 10, 20, 40, 60, 80, 100, 150, 300, 1000):
        H = s.z_f - s.z_t
        print("  %s: %4d yr at %4.0f s: parts %d, closings %d, failed solves %d; head b %.2f H %.4f; cells closed %d" % (mode, yr, time.time() - t0, parts, events, fails[0], s.b[0], H[0], int(s._closed.sum())), flush=True)
print("%s, relief %g m: %d yr in %.0f s; parts %d; closings %d; failed solves %d" % (mode, relief, yr, time.time() - t0, parts, events, fails[0]))
