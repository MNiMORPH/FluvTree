"""Does a gentler control of the step length carry the run through the fast
transitions?  Gravel test river, tapered transport, Xi = 0.01, banks widening in
0.07 yr, seed from Manning's n, supply twice the initial channel's load.
Arguments: controller ("double": halve on a failed solve, double after a success,
up to 1 yr, as in all runs so far; "gentle": halve on a failed solve; after a
success multiply by 1.3 if the solve took 4 iterations or fewer, hold if 5 to 8,
multiply by 0.7 if more; up to 1 yr); floodplain relief [m]; wall-time budget [s].
Prints time reached, steps, failed solves, mean step, and the head cell at the end.
Run: PYTHONPATH=../../src python step_control.py gentle 0 240"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
ctl, relief, budget = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = relief
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__.strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree); controller %s; floodplain relief %g m" % (ctl, relief))
t, dt, t0, steps, fails = 0.0, 1.0, time.time(), 0, 0
status = "reached the end"; marks = [10, 50, 100, 200, 500, 1000]
while t < 2000 * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    out = s._newton(dt * YR, 1e-6, 50)
    if not out[4]:
        fails += 1; dt *= 0.5
        if dt < 1e-7: status = "no step down to 1e-7 yr converges"; break
        continue
    s.z_t, s.z_f, s.h, s.b = out[:4]; s._finish_step(); t += dt; steps += 1
    if marks and t >= marks[0]:
        print("  t %.1f yr at %.0f s: %d steps, %d failed solves" % (t, time.time() - t0, steps, fails)); marks.pop(0)
    if ctl == "double":
        dt = 2 * dt
    else:
        it = s.last_iterations
        dt = dt * (1.3 if it <= 4 else 1.0 if it <= 8 else 0.7)
    dt = min(dt, 1.0, max(2000 - t, 1e-9))
H = s.z_f - s.z_t
print("%s at %.3f yr after %d steps and %d failed solves, %.0f s; mean step %.4f yr; head: width %.1f m, bank height %.3f m; narrowest channel %.2f m; cells at the seed's bank height %d" % (
    status, t, steps, fails, time.time() - t0, t / max(steps, 1), s.b[0], H[0], s.b.min(), int((H <= s._seed_height + 1e-3).sum())))
