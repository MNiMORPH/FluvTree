"""Where water comes back: which discharge changes the evolving channel's step
survives, on the network of zero_discharge_check.py (one step of 20 yr after
two on). Each case prints the parts and the time, or the error.

    PYTHONPATH=src python docs/analysis-discharge-each-step/return_probe.py <case>
"""
import sys
import time
import warnings

import numpy as np

import zero_discharge_check as z

case = sys.argv[1]
net = z.network()
warnings.simplefilter("ignore")
s = z.EvolvingChannelSolver(net, z.GRAVEL, Xi=0.1, k_w=z.K_W)
s.evolve(2, z.DT)
if case == "all_doubled":                       # every discharge doubled
    for seg in range(3):
        net.set_segment_field(seg, "Q", 2.0 * np.asarray(net.get_segment_field(seg, "Q")))
elif case == "trunk_halved":                    # tributary 1 off: the trunk halved
    z.set_trib(net, 0.0)
elif case == "back_from_half":                  # tributary 1 at half, then back
    z.set_trib(net, 0.5)
    s.evolve(2, z.DT)
    z.set_trib(net, 1.0)
elif case == "back_from_zero_short":            # off, then back with steps of 1 yr
    z.set_trib(net, 0.0)
    s.evolve(2, z.DT)
    z.set_trib(net, 1.0)
    z.DT = 1.0 * z.YR
t0 = time.time()
try:
    s.evolve(1, z.DT)
    print("%s: converged, %d parts, smallest %.3g s, %.1f s" % (
        case, s.last_substeps, min(s.last_substep_lengths), time.time() - t0))
except RuntimeError as err:
    print("%s: %s (%.1f s)" % (case, err, time.time() - t0))
