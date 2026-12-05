"""
Where the residual stalls in the first part of the first step at small
discharge (part_failure_check.py): Newton's iteration in h (the solver's own,
copied in scaled_depth_check.make_newton("h")) is run on the first part (the
whole step, 20 yr, or a part of the length [s] given as a second argument) and, at every iteration, prints the largest residual [m],
its block (bed: whole-cell balance; floodplain; energy), its node (segment,
index in segment), the damping accepted, and the smallest depth of
tributary 1 [m]. Network as in scaled_depth_check.py; f from the command line.

    PYTHONPATH=src python docs/analysis-scaled-depth/stall_row_check.py f [part]
"""
import sys
import warnings

import numpy as np
from scipy.sparse.linalg import spsolve

import scaled_depth_check as C
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

f = float(sys.argv[1])
C.install("h")
warnings.simplefilter("ignore")
net = C.network()
s = EvolvingChannelSolver(net, C.GRAVEL, Xi=0.1, k_w=C.K_W)
s.evolve(2, C.DT)
C.set_trib(net, f)
s._take_state()
s._closed_fixed = s._closed.copy()
n = s._n
seg = np.concatenate([np.full(L, i) for i, L in enumerate(s._lengths)])
pos = np.concatenate([np.arange(L) for L in s._lengths])
trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
dt = float(sys.argv[2]) if len(sys.argv) > 2 else C.DT
zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
old = (s.z_t, s.z_f, s.b)
res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
print("f = %g, first part of %.4g s, tol 1e-6 m" % (f, dt))
print("  iter  max|res| [m]  block       seg idx  damp       min h trib [m]")
blocks = ("bed", "floodplain", "energy")
for k in range(50):
    norm = np.max(np.abs(res))
    r = int(np.argmax(np.abs(res)))
    step = spsolve(J, -res)
    damp, ok = 1.0, False
    for _ in range(30):
        zt2, zf2, h2 = zt + damp * step[:n], zf + damp * step[n:2 * n], h + damp * step[2 * n:]
        if np.all(np.where(s._Qn == 0, h2 >= 0, h2 > 0)) and np.all((zf2 - zt2)[~s._closed_fixed] > 0):
            res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
            if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                ok = True
                break
        damp *= 0.5
    print("  %4d  %11.4e  %-10s  %3d %3d  %9.3e  %12.4e" % (
        k, norm, blocks[r // n], seg[r % n], pos[r % n], damp if ok else 0.0, h[trib].min()))
    if not ok:
        break
    zt, zf, h = zt2, zf2, h2
    res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
print("  tributary 1 depth at the end [m]:", np.array2string(h[trib], precision=3))
print("  tributary 1 thalweg change [m]:", np.array2string((zt - s.z_t)[trib], precision=3))
