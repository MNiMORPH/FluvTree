"""The gravel fill case through the solver's own time stepping (evolve, steps of
1 yr), with the trial switches set from the arguments.
Gravel test river, tapered transport, Xi = 0.01, banks widening in the time given,
no seed channel (channels erased and formed, 2026-11-29), supply twice the initial channel's load.
Arguments: floodplain relief [m]; "switch" or "free" (cells' open or closed state
decided between steps, or at every trial state); widening time [yr]; budget [s].
Run: PYTHONPATH=../../src python library_run.py 0.2 switch 0.07 240"""
import os, sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
relief, mode, T_w, budget = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, T_w),
                          sediment_partition=os.environ.get("PARTITION", "capacity"),
                          channel_blend=os.environ.get("BLEND", "0") == "1")
print("channel blends into its floodplain: %s" % s.channel_blend)
print("bed material divided within a cell by: %s" % s.sediment_partition)
s._floodplain_relief = relief; s._switch_between_steps = mode == "switch"
import os
s._width_relaxed = os.environ.get("WIDTH_RELAXED", "0") == "1"                        # trial, 2026-11-29
print("width over a step: %s" % ("relaxation towards the balance of widening and narrowing" if s._width_relaxed else "backward Euler root"))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__.strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree); relief %g m; %s; widening time %g yr" % (relief, mode, T_w))
t0, parts, events, warned, V0, acc = time.time(), 0, 0, 0, s.stored_volume(), 0.0
yr = 0; births = erased = 0
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    while yr < 2000 and time.time() - t0 < budget:
        s.evolve(nt=1, dt=YR); yr += 1
        parts += s.last_substeps; events += s.last_events; births += s.last_births; erased += s.last_erased
    warned = sum("did not converge" in str(x.message) for x in w)     # the solver's own warning only
H = s.z_f - s.z_t
print("%s: %d yr in %.0f s; %d parts of steps in all (%d beyond one per year); channels erased %d, formed %d; steps accepted unconverged %d; head: width %.1f m, bank height %.3f m; narrowest channel of the cells that have one %.2f m; cells closed %d" % (
    "reached the end" if yr == 2000 else "wall-time budget spent", yr, time.time() - t0, parts, parts - yr, erased, births, warned, s.b[0], H[0], s.b[~s._closed].min() if s._closed is not None and (~s._closed).any() else float("nan"),
    int(s._closed.sum()) if s._closed is not None else 0))
