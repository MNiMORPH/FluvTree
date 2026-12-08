"""The state of the head cells of the gravel fill case at each part of the
steps in which solves fail (years given), under the defaults: for cells 0 to 4
the bank height H [m], width b [m], depth h [m], and whether the cell has a
channel (o) or none (x); F marks a failed solve (state not advanced).
Arguments: transport law; first year printed; last year
Run: PYTHONPATH=../../src python closing_story.py wong_parker_tapered 19 19"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
law, y0, y1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
r = RIVERS["gravel"]
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law=law), Xi=0.01,
                          k_w=k_w_for_widening_time(r, 0.07))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
yr = [0]; t = [0.0]; orig = s._newton
def newton(dt, tol, max_iter):
    out = orig(dt, tol, max_iter)
    if y0 <= yr[0] <= y1:
        zt, zf, h, b, ok, norm = out
        if ok: t[0] += dt / YR
        H = zf - zt
        print("%s t %9.5f part %.2e it %2d | " % (" " if ok else "F", t[0], dt / YR, s.last_iterations) + " | ".join(
            "%s H %.4f b %7.3f h %.3f" % ("x" if s._closed_fixed[j] else "o", H[j], b[j], h[j]) for j in range(5)))
    return out
s._newton = newton
warnings.simplefilter("ignore")
for k in range(1, y1 + 1):
    yr[0] = k; t[0] = k - 1.0
    s.evolve(1, YR)
