"""Run the fill case for N years and save the state before every Newton solve
that fails (and the one before the converged solve that follows it).
Args: law rule kappa years tag.  Run: timeout 300 python capture.py wilcock_crowe law 0 6 wc_law_k0"""
import sys, time
import numpy as np
from common import make, snapshot, YR
law, rule, kappa, years, tag = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
s = make(law, rule, kappa)
orig = s._newton; count = [0]; fails = [0]; yr = [0]
def newton(dt, *a, **k):
    st = snapshot(s, dt); t = time.time(); out = orig(dt, *a, **k); count[0] += 1
    print("  yr %d solve %d dt %.5g yr: it %d, ok %s, res %.2e, %.1f s" % (yr[0] + 1, count[0], dt / YR, s.last_iterations, out[4], out[5], time.time() - t), flush=True)
    if not out[4]:
        fails[0] += 1
        np.savez("state_%s_y%d_s%d.npz" % (tag, yr[0] + 1, count[0]), it=s.last_iterations, res=out[5], **st)
    return out
s._newton = newton
t0 = time.time(); parts = 0
for y in range(years):
    yr[0] = y; s.evolve(nt=1, dt=YR); parts += s.last_substeps
    print("year %d: parts %d (cum %d), failed cum %d, closed %d, %.0f s" % (y + 1, s.last_substeps, parts, fails[0], int(s._closed.sum()), time.time() - t0), flush=True)
