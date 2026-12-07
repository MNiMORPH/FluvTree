"""The gravel filling run of docs/analysis-gravel-threshold (gravel test river, tapered
Wong-Parker, Xi 0.01, banks widening in 0.07 yr, supply twice the closure's load,
steps of 1 yr) under the solver's present defaults, with a floodplain relief given to
the constructor (so the start sees it). Prints years reached, parts, failed solves,
channels erased and formed, and the head channel, at checkpoints.
Arguments: relief [m], budget [s], years at most, and optionally the widening time [yr]
(default 0.07). Run from the worktree root."""
import os
import sys
import time
import warnings

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
for p in ("src", "tests", os.path.join("docs", "analysis-stage2-benchmark")):
    sys.path.insert(0, os.path.join(ROOT, p))
from rivers import RIVERS, YR, net, k_w_for_widening_time     # noqa: E402
from fluvtree.closures.gravel import GravelClosure            # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver, StepStalledError  # noqa: E402

relief, budget, most = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
Tw = float(sys.argv[4]) if len(sys.argv) > 4 else 0.07
r = RIVERS["gravel"]
warnings.simplefilter("ignore")
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law="wong_parker_tapered"),
                          Xi=0.01, k_w=k_w_for_widening_time(r, Tw), _floodplain_relief=relief)
sec = s._section(s.h, s.z_f - s.z_t, s.b)
print("widening time %g yr" % Tw)
print("relief %g m: start, cell 0: b %.3f m, h %.4f m, widening %.4e, narrowing %.4e m/s; supply %.5f m3/s"
      % (relief, s.b[0], s.h[0], s.k_w * sec["widening"][0], s.k_n * sec["narrowing"][0], s._supply.sum()), flush=True)
fails, iters = [0], [0]
orig = s._newton


def newton(*a, **k):
    out = orig(*a, **k)
    if not out[4]:
        fails[0] += 1
    return out


s._newton = newton
t0, parts, erased, formed, yr, why = time.time(), 0, 0, 0, 0, "budget"
marks = (1, 2, 5, 10, 20, 40, 60, 80, 100, 150, 200, 300, 500, 1000, 2000)
try:
    while yr < most and time.time() - t0 < budget:
        s.evolve(nt=1, dt=YR)
        yr += 1
        parts += s.last_substeps
        erased += s.last_erased
        formed += s.last_births
        if yr in marks:
            H = s.z_f - s.z_t
            print("  %4d yr at %4.0f s: parts %d, failed solves %d, erased %d, formed %d; head b %.2f m, H %.4f m; "
                  "cells without a channel %d; max bank %.3f m" % (
                      yr, time.time() - t0, parts, fails[0], erased, formed, s.b[0], H[0],
                      int(np.sum(H <= 0)), H.max()), flush=True)
    if yr >= most:
        why = "done"
except StepStalledError as e:
    why = "StepStalledError: %s" % str(e)[:200]
except Exception as e:                                      # noqa: BLE001  (a measurement: report it)
    why = "%s: %s" % (type(e).__name__, str(e)[:200])
H = s.z_f - s.z_t
print("relief %g m: %d yr in %.0f s (%s); parts %d; failed solves %d; erased %d; formed %d; head b %.2f m, H %.4f m; "
      "widths %.1f to %.1f m; banks %.3f to %.3f m" % (relief, yr, time.time() - t0, why, parts, fails[0], erased,
                                                        formed, s.b[0], H[0], s.b.min(), s.b.max(), H.min(), H.max()))
