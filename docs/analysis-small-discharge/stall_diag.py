"""
What Newton's iteration of the coupled step does in the first part after tributary
1's discharge is cut to f times what it was (network of parts_table.py: two
steps of 20 yr on, then the cut). The loop is a copy of the solver's
``_newton`` (in eta = h / h_ref, damped by halving until the largest residual
falls and every eta stays positive), with prints. Then the flow alone
(``_flow_only``, max_iter 40, tol 1e-9 m) from the same start.

Arguments: f, the start ("last": the depth of the last step, the solver's own;
"scaled": h (Q_new / Q_old)^(3/5) where the discharge changed), the length of
the part [s] ("full" for 20 yr).

Columns per iteration
  it        iteration
  max|res|  largest residual [m] (bed: whole-cell balance; fp: floodplain
            balance; energy: energy equation of the node)
  block     the row's block
  seg idx   the row's node (segment, index in segment)
  damp      damping accepted (0: none found in 30 halvings; the solve ends)
  n_pond    nodes of tributary 1 with depth above 10 times the normal depth
            h_n of a wide channel at the new discharge on the slope of the
            floodplain to the node below (the h_ref of ``_depth_scale`` before
            rounding)
  min h     smallest depth in tributary 1 [m]
  stepN/h   at the row's node, Newton's full step in depth over the depth
At the start and at the end: depth over h_n along tributary 1, and the
Froude number at the start (u / sqrt(g h), wide channel).

    PYTHONPATH=<src>:. python stall_diag.py f last|scaled full|<seconds>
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
net = Z.network()
s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W)
s.evolve(2, Z.DT)
Q_old = s._Qn.copy()
Z.set_trib(net, f)
s._take_state()
if start == "scaled":
    ratio = np.where(Q_old > 0, s._Qn / np.where(Q_old > 0, Q_old, 1.0), 1.0)
    s.h = s.h * ratio ** 0.6
dt = Z.DT if part == "full" else float(part)
n = s._n
seg = np.concatenate([np.full(L, i) for i, L in enumerate(s._lengths)])
pos = np.concatenate([np.arange(L) for L in s._lengths])
trib = slice(s._starts[1], s._starts[1] + s._lengths[1])


def h_normal():
    zf = s.z_f
    z_d = np.where(s._down < 0, s.z_bl, zf[np.maximum(s._down, 0)])
    S_ref = np.maximum((zf - z_d) / s._Ldown, 1e-9)
    return (s._Qn / (s._K * s.b * np.sqrt(S_ref))) ** 0.6


hn = h_normal()
print("f = %g, start %s, part %.4g s, tol 1e-6 m, max_iter 50" % (f, start, dt))
print("  start: h / h_n along tributary 1:", np.array2string(s.h[trib] / hn[trib], precision=3))
u = s._Qn / (s.b * s.h)
print("  start: Froude along tributary 1:", np.array2string((u / np.sqrt(s.g * s.h))[trib], precision=2))

# the coupled solve, as _newton
s._closed_fixed = s._closed.copy()
zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
h_ref = s._depth_scale()
eta = h / h_ref
columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
old = (s.z_t, s.z_f, s.b)
res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
blocks = ("bed", "fp", "energy")
print("  it   max|res| [m]  block   seg idx  damp       n_pond  min h [m]    stepN/h")
for k in range(50):
    norm = np.max(np.abs(res))
    if norm < 1e-6:
        print("  converged in %d iterations" % k)
        break
    r = int(np.argmax(np.abs(res)))
    step = spsolve((J @ columns).tocsc(), -res)
    node = r % n
    ratio_step = step[2 * n + node] * h_ref[node] / h[node]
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
    print("  %2d   %11.4e  %-6s  %3d %3d  %9.3e  %6d  %11.4e  %10.3e" % (
        k, norm, blocks[r // n], seg[node], pos[node], damp if ok else 0.0,
        int(np.sum(h[trib] > 10 * hn[trib])), h[trib].min(), ratio_step))
    if not ok:
        print("  stopped: no damping lowers the largest residual")
        break
    zt, zf, eta, h = zt2, zf2, eta2, h2
    res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
print("  end: h / h_n along tributary 1:", np.array2string(h[trib] / hn[trib], precision=3))
r = np.abs(res)
top = np.argsort(r)[::-1][:6]
print("  end: largest rows:", ", ".join("%s (%d,%d) %.3g" % (blocks[i // n], seg[i % n], pos[i % n], r[i])
                                         for i in top))

# the flow alone from the same start
for it in (40, 200):
    hf, okf = s._flow_only(tol=1e-9, max_iter=it)
    print("  flow alone from this start, max_iter %d: converged %s; h / h_n trib min %.3g max %.3g"
          % (it, okf, (hf[trib] / hn[trib]).min(), (hf[trib] / hn[trib]).max()))
