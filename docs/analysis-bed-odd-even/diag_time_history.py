"""How the bed's odd-even pattern on the light Beaver Y arises in time: 0.1 yr from the solver's
normal-flow start in N equal steps (argument; default 20), the change of the channel bed dz_t at
nodes 4-9, the depth over the banks and the width, printed after each step. If the pattern grows
from small, step after step, it is an instability; if it is there after the first short step and
its size follows the step, it is the response to the start.
Run: python diag_time_history.py [N] [fit]   (fit: "none" or "fit")
"""
import os, sys, warnings, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-two-flow"))
warnings.simplefilter("ignore")
import beaver_y as Y
np.set_printoptions(precision=4, suppress=True, linewidth=200)
YR = 3.15576e7
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20
fit = (sys.argv[2] if len(sys.argv) > 2 else "none") == "fit"
net, s = Y.build("divided")
s._friction_fit = 10.0 / 3.0 if fit else None
z0, b0 = s.z_t.copy(), s.b.copy()
print("divided, friction_fit %s, 0.1 yr in %d steps" % (s._friction_fit, N))
t0 = time.time()
for k in range(N):
    s.evolve(1, 0.1 * YR / N)
    H = s.z_f - s.z_t
    print("t %.4f yr parts %d  dz_t 4-9 %s  y 4-9 %s  db 4-9 %s" % (
        0.1 * (k + 1) / N, s.last_substeps, (s.z_t - z0)[4:10], (s.h - H)[4:10], (s.b - b0)[4:10]))
    sys.stdout.flush()
print("%.1f s" % (time.time() - t0))
