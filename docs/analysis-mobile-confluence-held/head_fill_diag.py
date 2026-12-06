"""
How the head of tributary 1 fills under a raised supply at a held width
(mobile_confluence.py's case): the run advanced in short steps, and after
each, at the first three nodes of tributary 1: bank height H = z_f - z_t [m],
depth h [m], flow depth over the floodplain y [m], channel load Qc and
floodplain load Qf of the node's section [m3/s], and the Shields number of
the channel over critical, h S_f / (R D) / tau*_c with S_f the section's
friction slope. Also the start: h - H at every node (whether the
initial channel is over bank).
Run: PYTHONPATH=src python docs/analysis-mobile-confluence-held/head_fill_diag.py RATIO DX FACTOR STEP_YR NSTEPS
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mobile_confluence as M          # noqa: E402

ratio, dx, factor = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
step, n = float(sys.argv[4]), int(sys.argv[5])
s, supply = M.held(ratio, dx, "energy", "defaults")
print(__doc__)
print("case %s dx %g, supply of tributary 1 x %g, steps of %g yr" % (ratio, dx, factor, step))
print("start: max |h - H| %.3e m, max (h - H) %.3e m" % (np.max(np.abs(s.h - (s.z_f - s.z_t))),
                                                        np.max(s.h - (s.z_f - s.z_t))))
s.network.set_Q_s_0(supply[s._segs[1]] * factor, head=s._segs[1])
print("supply of tributary 1: %.5e m3/s (its start load %.5e)" % (supply[s._segs[1]] * factor,
                                                                  supply[s._segs[1]]))
j0 = int(s._starts[1])


def show(t):
    H = s.z_f - s.z_t
    sec = s._section(s.h, H, s.b)
    tau = s.h * sec["S"] / (M.GRAVEL.R * M.GRAVEL.D) / M.GRAVEL.tau_star_c
    for j in range(j0, j0 + 3):
        print("t %7.4f yr node %d: H %.4f h %.4f y %.4f Qc %.4e Qf %.4e S_f %.5f Shields/crit %.3f"
              % (t, j - j0, H[j], s.h[j], sec["y"][j], sec["Qc"][j], sec["Qf"][j], sec["S"][j], tau[j]))


show(0.0)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for k in range(n):
        try:
            s.evolve(1, step * M.YR)
        except Exception as e:                       # noqa: BLE001
            print("step %d: %s: %s" % (k + 1, type(e).__name__, str(e)[:200]))
            show((k + 1) * step)
            break
        show((k + 1) * step)
