"""
Assessment for Stage 2 (not built): if the state carried eta = h / h_ref rather
than h, a change of discharge would move the depth with it, h = h_ref(new) eta
= h_old (Q_new / Q_old)^(3/5), at the start of the next solve. Here that start
value is put in by hand (the depth written on the network before the step, as
another process could) and the first step after the change is compared with
the solver's own start (the depth of the last step). Network and discharges
as in scaled_depth_check.py (tributary 1 at f of its discharge, trunk the
sum; two steps of 20 yr on, then one step). Printed: f, start, parts of the
step, seconds, smallest depth of tributary 1 [m] at the end, and the largest
difference of thalweg, floodplain and width between the two starts [m].

    PYTHONPATH=src python docs/analysis-scaled-depth/start_value_check.py f ...
"""
import sys
import time
import warnings

import numpy as np

import scaled_depth_check as C
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

C.install("solver")
warnings.simplefilter("ignore")
print("  f       start        parts   sec    min h trib [m]   max|dz_t|   max|dz_f|   max|db|")
for f in [float(a) for a in sys.argv[1:]]:
    out = {}
    for start in ("last depth", "scaled"):
        net = C.network()
        s = EvolvingChannelSolver(net, C.GRAVEL, Xi=0.1, k_w=C.K_W)
        s.evolve(2, C.DT)
        Q_old = s._Qn.copy()
        C.set_trib(net, f)
        if start == "scaled":
            s._take_state()
            ratio = np.where(Q_old > 0, s._Qn / np.where(Q_old > 0, Q_old, 1.0), 1.0)
            s.h = s.h * ratio ** 0.6
        t0 = time.time()
        s.evolve(1, C.DT)
        trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
        out[start] = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
        line = "  %-6g  %-11s  %5d  %6.2f  %13.6e" % (f, start, s.last_substeps, time.time() - t0,
                                                      s.h[trib].min())
        if start == "scaled":
            line += "  %10.3e  %10.3e  %10.3e" % tuple(
                np.max(np.abs(a - b)) for a, b in zip(out["scaled"], out["last depth"]))
        print(line, flush=True)
