"""
The fifth step after the cut, which fails at f = 1e-3 and 1e-12 (parts_table.py:
"does not converge at any length of step ..., and the flow is supercritical in
5 cells (first: 0)"). Network of parts_table.py; two steps of 20 yr on, then
four with tributary 1 at f times its discharge; then the state before the
fifth is printed, and Newton's iteration (a copy of ``_newton`` with prints) is
run on a part of 2^-24 of the step (37.6 s, the least length ``_march`` takes).

Printed before the fifth step, per node of tributary 0 (segment 0; index 0 is
the channel head) and the first three nodes of the trunk: thalweg z_t and
floodplain z_f [m], bank height H [m], width b [m], depth h [m], Froude number
(u / sqrt(g h), u = Q / (b h), in bank), whether a channel (False: none), and
whether supercritical (``_supercritical``). Then per Newton iteration: largest
residual [m], its block and node, damping accepted.

    PYTHONPATH=<src>:. python step5_diag.py <form> <f>
"""
import sys
import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

form, f = sys.argv[1], float(sys.argv[2])
warnings.simplefilter("ignore")
np.set_printoptions(linewidth=140)
print(__doc__)
net = Z.network()
s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form)
s.evolve(2, Z.DT)
Z.set_trib(net, f)
for k in range(4):
    s.evolve(1, Z.DT)
    print("step %d after the cut: parts %d" % (k + 1, s.last_substeps))
s._take_state()
n = s._n
seg = np.concatenate([np.full(L, i) for i, L in enumerate(s._lengths)])
pos = np.concatenate([np.arange(L) for L in s._lengths])
fast = s._supercritical()
Fr = s._Qn / (s.b * s.h) / np.sqrt(s.g * s.h)
print("\nbefore the fifth step, form %s, f = %g" % (form, f))
print("  seg idx   z_t [m]    z_f [m]    H [m]     b [m]     h [m]    Froude  channel  supercritical")
for i in list(range(s._starts[0], s._starts[0] + 20)) + list(range(s._starts[2], s._starts[2] + 3)):
    print("  %3d %3d  %9.4f  %9.4f  %7.4f  %8.3f  %8.4f  %6.3f  %-7s  %s" % (
        seg[i], pos[i], s.z_t[i], s.z_f[i], s.z_f[i] - s.z_t[i], s.b[i], s.h[i], Fr[i],
        not s._closed[i] if s._closed is not None else "-", fast[i]))
print("  supercritical cells:", [(int(seg[i]), int(pos[i])) for i in np.flatnonzero(fast)])

dt = Z.DT * 2.0 ** -24
s._closed_fixed = s._closed.copy()
zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
h_ref = s._depth_scale()
eta = h / h_ref
columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
old = (s.z_t, s.z_f, s.b)
res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
blocks = ("bed", "fp", "energy")
print("\nNewton on a part of %.3g s" % dt)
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
        rr = np.abs(res)
        top = np.argsort(rr)[::-1][:6]
        print("  largest rows:", ", ".join("%s (%d,%d) %.3g" % (blocks[i // n], seg[i % n], pos[i % n], rr[i])
                                            for i in top))
        break
    zt, zf, eta, h = zt2, zf2, eta2, h2
    res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
