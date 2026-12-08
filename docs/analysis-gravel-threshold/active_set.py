"""Forecast the closing of a channel and switch its state between steps, not inside
a solve.  (AW, 2026-11-29: "I wonder if ... we can forecast when the channel is
going to collapse and disappear / fill in. This could help us to 'switch states'
smoothly.")

In the solver the floodplain's row of a cell is either its sediment balance (an
open channel) or "bank height = the seed's" (a closed one), chosen anew at every
trial state of Newton's iteration. Here the choice is held through each solve:
  - a cell is closed or open for the whole step, as decided before it;
  - if an open cell ends a step with its bank below the seed's, the step is
    refused and retaken to the time at which the bank reaches the seed's height
    (by linear interpolation over the refused step, times 0.98), and a cell within
    1e-4 m of the seed's height that is still filling is closed for the next step;
  - a closed cell whose floodplain balance, at the seed's bank height, says the
    channel would deepen (F < 0) is opened for the next step.
Step length otherwise: halved on a failed solve, doubled after a success, to 1 yr.
Gravel test river, tapered transport, Xi = 0.01, banks widening in 0.07 yr, seed
from Manning's n, supply twice the initial channel's load.
Arguments: floodplain relief [m]; wall-time budget [s]; "fixed" or "free" (the
solver's own choice at every trial state, for comparison).
Run: PYTHONPATH=../../src python active_set.py 0 240 fixed"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
relief, budget, mode = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = relief
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, Hs = s._n, s._seed_height
print(__doc__.strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree); floodplain relief %g m; state of each cell %s through a solve" % (relief, mode))
closed = np.zeros(n, bool)
t, dt, t0, steps, fails, events, refused = 0.0, 1.0, time.time(), 0, 0, 0, 0
marks = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]; status = "reached the end"
while t < 2000 * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    s._closed_fixed = closed.copy() if mode == "fixed" else None
    H0 = s.z_f - s.z_t
    out = s._newton(dt * YR, 1e-6, 50)
    if not out[4]:
        fails += 1; dt *= 0.5
        if dt < 1e-7: status = "no step down to 1e-7 yr converges"; break
        continue
    if mode == "fixed":
        H1 = out[1] - out[0]
        low = ~closed & (H1 < Hs - 1e-9)
        if low.any():                                  # an open channel went below the seed
            frac = np.min((H0[low] - Hs) / (H0[low] - H1[low]))
            if frac < 1e-6:                            # it is at the seed already: close it
                closed |= low & (H0 - Hs < 1e-4); events += int((low & (H0 - Hs < 1e-4)).sum())
                if not (low & (H0 - Hs < 1e-4)).any(): dt *= 0.5
            else:
                dt *= 0.98 * frac
            refused += 1
            continue
    s.z_t, s.z_f, s.h, s.b = out[:4]; s._finish_step(); t += dt; steps += 1
    if mode == "fixed":
        H1 = s.z_f - s.z_t
        s._closed_fixed = closed.copy()
        s._system(s.z_t, s.z_f, s.h, s.b, s.z_t, s.z_f, s.b, dt * YR, False)   # F at the new state
        newly = ~closed & (H1 - Hs < 1e-4) & (H1 < H0)          # at the seed and still filling
        reopen = closed & (s._last_F < 0)
        events += int(newly.sum() + reopen.sum())
        closed = (closed | newly) & ~reopen
    if marks and t >= marks[0]:
        H = s.z_f - s.z_t
        print("  t %.2f yr at %.0f s: %d steps, %d failed solves, %d steps retaken to an event, %d switches of state; cells closed %d; head width %.1f m, bank %.3f m; narrowest %.2f m" % (
            t, time.time() - t0, steps, fails, refused, events, int(closed.sum()) if mode == "fixed" else int((H <= Hs + 1e-6).sum()), s.b[0], H[0], s.b.min()))
        marks.pop(0)
    dt = min(2 * dt, 1.0, max(2000 - t, 1e-9))
H = s.z_f - s.z_t
print("%s at %.3f yr after %d steps, %d failed solves, %d steps retaken to an event, %d switches of state, %.0f s; head: width %.1f m, bank height %.3f m; narrowest channel %.2f m" % (
    status, t, steps, fails, refused, events, time.time() - t0, s.b[0], H[0], s.b.min()))
