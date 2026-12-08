"""Wong and Parker, law face with the width the cell's own (w_own), kappa 0:
run to year 30, then print every solve of the following years for a wall
budget, and the head-cell table at year 30. Args: variant seconds.
Run: timeout 400 python wp_own_stall.py w_own 150"""
import sys, time
import numpy as np
from common import make, YR
from variants import install, VARIANTS
from state_table import table
name, secs = sys.argv[1], float(sys.argv[2])
s = make("wong_parker", "law", 0.0); install(s, *VARIANTS[name])
for y in range(30): s.evolve(nt=1, dt=YR)
print("variant %s, Wong and Parker, at year 30: cells without a channel %s" % (name, np.flatnonzero(s._closed)))
table(s, s.z_t, s.z_f, s.h, s.b, NC=9, tr=0.0495)
orig = s._newton; t0 = time.time(); cnt = [0]
def newton(dt, *a, **k):
    out = orig(dt, *a, **k); cnt[0] += 1
    if cnt[0] <= 60 or cnt[0] % 50 == 0:
        print("  solve %d dt %.4g yr: iterations %d, converged %s, residual %.2e" % (cnt[0], dt / YR, s.last_iterations, out[4], out[5]), flush=True)
    if time.time() - t0 > secs:
        print("budget reached after %d solves; closed %s; least H among open cells %.3e at cell %d" % (cnt[0], np.flatnonzero(s._closed), np.min(np.where(s._closed, np.inf, s.z_f - s.z_t)), int(np.argmin(np.where(s._closed, np.inf, s.z_f - s.z_t)))))
        table(s, s.z_t, s.z_f, s.h, s.b, NC=9, tr=0.0495); sys.exit(0)
    return out
s._newton = newton
for y in range(31, 41):
    s.evolve(nt=1, dt=YR); print("year %d: parts %d, closed %s" % (y, s.last_substeps, np.flatnonzero(s._closed)), flush=True)
