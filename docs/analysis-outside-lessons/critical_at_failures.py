"""How near critical flow the gravel fill case stands where its solves fail.
At the start of each solve: the least dE/dh over the cells (E the specific
energy of the whole section, which the solver's check of supercritical flow
uses: 1 for still water, 0 at critical flow, negative for supercritical), the
cell that has it and whether that cell has a channel; then whether the solve
converged. Printed: every failed solve, and the two groups' summaries.
Arguments: transport law; years; then name=value options of the solver.
Run: PYTHONPATH=../../src python critical_at_failures.py wong_parker_tapered 20"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
law, years = sys.argv[1], int(sys.argv[2])
r = RIVERS["gravel"]
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law=law), Xi=0.01,
                          k_w=k_w_for_widening_time(r, 0.07))
for a in sys.argv[3:]:
    k, v = a.split("=", 1); assert hasattr(s, k), k; setattr(s, k, eval(v))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
rows, yr, orig = [], [0], s._newton
def slope_of_E():
    H, dh = s.z_f - s.z_t, 1e-6 * s.h
    return (s._section(s.h + dh, H, s.b)["E"] - s._section(s.h - dh, H, s.b)["E"]) / (2 * dh)
def newton(dt, tol, max_iter):
    d = slope_of_E(); j = int(np.argmin(d))
    out = orig(dt, tol, max_iter)
    rows.append((yr[0], dt / YR, float(d[j]), j, bool(s._closed_fixed[j]), int((d < 0).sum()), bool(out[4])))
    return out
s._newton = newton
print("start: least dE/dh %.3f (the channel in bank, every cell)" % slope_of_E().min())
warnings.simplefilter("ignore")
for k in range(1, years + 1):
    yr[0] = k
    try:
        s.evolve(1, YR)
    except RuntimeError as e:
        print("stopped in year %d: %s" % (k, e)); break
for x in rows:
    if not x[6]:
        print("  failed: yr %2d part %.2e yr; least dE/dh %+.3f at cell %d (%s); supercritical cells %d"
              % (x[0], x[1], x[2], x[3], "no channel" if x[4] else "channel", x[5]))
for name, ok in (("failed", False), ("converged", True)):
    v = np.array([x[2] for x in rows if x[6] is ok])
    if v.size:
        print("%s solves: %d; least dE/dh at their start: median %.3f, smallest %.3f, largest %.3f; "
              "with a supercritical cell: %d; with least dE/dh below 0.2: %d"
              % (name, v.size, np.median(v), v.min(), v.max(), int((v < 0).sum()), int((v < 0.2).sum())))
