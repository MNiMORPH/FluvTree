"""Controlled test: the SAME saved solves (state before the solve, same step)
under variants of the law face. Each is the solver's own _newton (tol 1e-6 m,
50 iterations). Args: comma list of variants, then state files.
Run: timeout 900 python replay_variants.py base,w_mean2 state_wc_law_k0_y[2-5]_*.npz"""
import sys, time
import numpy as np
from common import make, restore, YR
from variants import install, VARIANTS
names = sys.argv[1].split(","); files = sys.argv[2:]
for name in names:
    conv = 0
    for f in files:
        s = make(); st = np.load(f); dt = restore(s, st); install(s, *VARIANTS[name]); t = time.time()
        out = s._newton(dt, 1e-6, 50); conv += bool(out[4])
        print("%-26s | %-32s | dt %.5g yr | iterations %2d | converged %-5s | residual %.2e | %.1f s" % (name, f, dt / YR, s.last_iterations, out[4], out[5], time.time() - t), flush=True)
    print("TOTAL %-26s | converged %d of %d" % (name, conv, len(files)), flush=True)
