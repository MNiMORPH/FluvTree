"""
What holds the residual when tributary 1 comes back in one step. Network of
parts_table.py; two steps of 20 yr on, two with tributary 1 at f times its
discharge (the trunk carrying the sum), then tributary 1 back to its whole
discharge. Newton's iteration (a copy of ``_newton`` with prints, as in
stall_diag.py) on the first part of the return, of length dt [s] ("full": 20
yr), from the solver's own start or from the rescaled one (start "scaled":
h (Q_new / Q_old)^(3/5) where the discharge changed; the solver's start from
critical depth where it had none).

Printed at the start: for tributaries 0 and 1, the largest Froude number
(u / sqrt(g h), in bank), the cells that ``_supercritical`` flags, and the
smallest and largest depth [m]. Per iteration: largest residual [m], its
block and node, damping accepted, the five largest rows at the end.

    PYTHONPATH=<src>:. python return_diag.py <f> own|scaled full|<seconds>
"""
import sys
import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

f, start, part = float(sys.argv[1]), sys.argv[2], sys.argv[3]
warnings.simplefilter("ignore")
print(__doc__)
net = Z.network()
s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W)
s.evolve(2, Z.DT)
Z.set_trib(net, f)
s.evolve(2, Z.DT)
Q_old = s._Qn.copy()
Z.set_trib(net, 1.0)
s._take_state()
if start == "scaled":
    was = Q_old > 0
    moved = was & (s._Qn != Q_old)
    s.h = np.where(moved, s.h * (s._Qn / np.where(was, Q_old, 1.0)) ** 0.6, s.h)
dt = Z.DT if part == "full" else float(part)
n = s._n
seg = np.concatenate([np.full(L, i) for i, L in enumerate(s._lengths)])
pos = np.concatenate([np.arange(L) for L in s._lengths])
Fr = s._Qn / (s.b * s.h) / np.sqrt(s.g * s.h)
fast = s._supercritical()
print("f = %g, start %s, part %.4g s" % (f, start, dt))
for t in (0, 1):
    sl = slice(s._starts[t], s._starts[t] + s._lengths[t])
    print("  tributary %d: largest Froude %.3g; supercritical at %s; depth %.4g to %.4g m"
          % (t, Fr[sl].max(), list(np.flatnonzero(fast[sl])), s.h[sl].min(), s.h[sl].max()))

s._closed_fixed = s._closed.copy()
zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
h_ref = s._depth_scale()
eta = h / h_ref
columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
old = (s.z_t, s.z_f, s.b)
res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
blocks = ("bed", "fp", "energy")
print("  it   max|res| [m]  block   seg idx  damp")
for k in range(50):
    if res is None:
        print("  no width at the trial state")
        break
    norm = np.max(np.abs(res))
    if norm < 1e-6:
        print("  converged in %d iterations" % k)
        break
    r = int(np.argmax(np.abs(res)))
    step = spsolve((J @ columns).tocsc(), -res)
    damp, ok = 1.0, False
    for _ in range(30):
        zt2, zf2, eta2 = zt + damp * step[:n], zf + damp * step[n:2 * n], eta + damp * step[2 * n:]
        h2 = h_ref * eta2
        if np.all(np.where(s._Qn == 0, eta2 >= 0, eta2 > 0)) and np.all(
                (zf2 - zt2)[~s._closed_fixed] > 0):
            res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
            if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                ok = True
                break
        damp *= 0.5
    print("  %2d   %11.4e  %-6s  %3d %3d  %9.3e" % (k, norm, blocks[r // n], seg[r % n], pos[r % n],
                                                    damp if ok else 0.0))
    if not ok:
        print("  stopped: no damping lowers the largest residual")
        break
    zt, zf, eta, h = zt2, zf2, eta2, h2
    res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
if res is not None:
    rr = np.abs(res)
    top = np.argsort(rr)[::-1][:5]
    print("  largest rows at the end:", ", ".join("%s (%d,%d) %.3g" % (
        blocks[i // n], seg[i % n], pos[i % n], rr[i]) for i in top))
