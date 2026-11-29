"""The head cells in the first years after the supply doubles.
Gravel fill case (tapered transport, Xi = 0.01, banks 0.07 yr, supply doubled,
width as a relaxation, no seed), relief from the command line, through evolve in
steps of a year, for the number of years given. Every solve is listed as it is
tried (length of the part, converged or failed, iterations), and after every
accepted part the state of cells 0, 1 and 2: channel or none; bank height H [m];
width b [m]; depth in the channel h [m]; share of the water over the floodplain;
the channel's load over the supply; and channels erased and formed so far.
Run: PYTHONPATH=../../src python head_first_year_probe.py 0 3"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
relief, years = float(sys.argv[1]), int(sys.argv[2])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = relief; s._width_relaxed = True
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__); print("relief %g m; supply %.4f m3/s" % (relief, s._supply.sum()))
t = [0.0]; tally = dict(erased=0, born=0)

def state(tag):
    H = s.z_f - s.z_t; sec = s._section(s.h, H, s.b)
    cl = s._closed if s._closed is not None else np.zeros(s._n, bool)
    print("%s t %.4f yr | " % (tag, t[0]) + " | ".join("%d %s H %.3f b %.2f h %.3f phi %.2f Qc/supply %.2f" % (
        j, "none   " if cl[j] else "channel", H[j], s.b[j], s.h[j], sec["phi"][j], sec["Qc"][j] / s._supply.sum()) for j in range(3))
        + " | erased %d formed %d" % (tally["erased"] + s.last_erased, tally["born"] + s.last_births), flush=True)

state("start   ")
inner, fin = s._newton, s._finish_step
def watched(dt, tol, max_iter):
    out = inner(dt, tol, max_iter)
    print("   solve of %.3e yr: %s, %d iterations, residual %.1e m" % (dt / YR, "converged" if out[4] else "FAILED", s.last_iterations, out[5]), flush=True)
    watched.last = dt
    return out
def finished():
    fin(); t[0] += watched.last / YR; state("accepted")
s._newton, s._finish_step = watched, finished
warnings.simplefilter("ignore")
for _ in range(years):
    s.evolve(nt=1, dt=YR); tally["erased"] += s.last_erased; tally["born"] += s.last_births
