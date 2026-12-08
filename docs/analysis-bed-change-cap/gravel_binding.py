"""Where the cap binds on the filling gravel river (long_cost.py's gravel run), cap 0.1 of depth,
the first year: for every converged solve, the node of the largest |dz_t| / h0, its depth h0, its
|dz_t|, whether it has a channel, and whether the part was taken again.
Run: python gravel_binding.py"""
import os, sys, warnings, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import long_cost as LC
warnings.simplefilter("ignore")
s = LC.D._filling_river()[0]
s._bed_cap, s.max_parts = 0.1, None
print(__doc__)
print("nodes", s._n, "depths at start", np.round(s.h, 3))
rows = []
newton = s._newton
def w(dt, tol, mi):
    z0, h0, closed = s.z_t.copy(), s.h.copy(), s._closed.copy()
    out = newton(dt, tol, mi)
    if out[4]:
        m = np.abs(out[0] - z0) / h0
        j = int(np.argmax(m))
        rows.append((dt / LC.YR, j, h0[j], abs(out[0][j] - z0[j]), m[j], bool(closed[j])))
    return out
s._newton = w
s.evolve(1, LC.YR)
print("parts", s.last_substeps, "cuts", s.last_bed_cuts, "closed after", np.flatnonzero(s._closed))
c = collections.Counter((r[1], r[5]) for r in rows)
print("binding node (node, no channel): count", dict(c))
for r in rows[:8] + rows[-8:]:
    print("  part %.2e yr node %d h0 %.4f |dz| %.5f ratio %.3f no-channel %s" % r)
