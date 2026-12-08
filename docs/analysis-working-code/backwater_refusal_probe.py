"""Why trial states are refused in the stuck step of the sand backwater (the step
from 3.25 yr; state from backwater_return_states.npz). Newton's iteration as the
solver does it; per iteration: the residual; the damping taken; the smallest
energy slope between two nodes over the starting bed slope and the node above
that face; and, for the full Newton step and for a hundredth of it, why the
trial state is refused if it is: a depth not positive, a bank below zero, a
width with no value, or flow up the energy line (with the face and its slope).
At the end: the energy line (thalweg + specific energy) [m], the water surface
[m], the velocity head [m], the width [m] and the share of water over the
floodplain at nodes 90 to 100 for the last iterate.
Run: PYTHONPATH=../../src python backwater_refusal_probe.py"""
import sys, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
r = RIVERS["sand"]; c = r["c"]; X = r["X"]; st = np.load("backwater_return_states.npz")
rn = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                   B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=float(st["Qs"]))
s = EvolvingChannelSolver(rn, c, Xi=0.1, k_w=k_w_for_widening_time(r, 0.07), water_level=3.0)
print(__doc__); n = s._n; which = int(sys.argv[1]) if len(sys.argv) > 1 else 13
s.z_t, s.z_f, s.h, s.b = (st["%s_%d" % (nm, which)].copy() for nm in ("z_t", "z_f", "h", "b"))
s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); dt = 0.25 * YR
old = (s.z_t, s.z_f, s.b)
def why(zt, zf, h, b):
    if not np.all(h > 0): return "a depth not positive (node %d)" % int(np.argmin(h))
    if not np.all(zf - zt > 0): return "a bank below zero (node %d)" % int(np.argmin(zf - zt))
    bb = s._width(h, zf - zt, b, old[2], dt)
    if not np.all(np.isfinite(bb)): return "a width with no value (node %d)" % int(np.flatnonzero(~np.isfinite(bb))[0])
    q = s._section(h, zf - zt, bb); Sf = s._face_slope(zt, q)
    if not np.all(Sf > 0): return "flow up the energy line below node %d (slope %.3e, %.4f of the bed's)" % (int(s._inn[np.argmin(Sf)]), Sf.min(), Sf.min() / r["S0"])
    return None
def least(zt, zf, h, b):
    q = s._section(h, zf - zt, b); Sf = s._face_slope(zt, q); k = int(np.argmin(Sf)); return Sf[k] / r["S0"], int(s._inn[k])
zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True); norm = np.max(np.abs(res))
print("\nit  residual    damping   least energy slope/S0 (below node) | the full step | a hundredth of it")
for it in range(12):
    if norm < 1e-6: print("%2d  %.3e  converged" % (it, norm)); break
    step = spsolve(J, -res); damp, good = 1.0, False
    for _ in range(30):
        z1, z2, h2 = zt + damp * step[:n], zf + damp * step[n:2*n], h + damp * step[2*n:]
        if np.all(h2 > 0) and np.all(z2 - z1 > 0):
            r2, b2, _ = s._reduced(z1, z2, h2, b, old, dt, False)
            if r2 is not None and np.all(np.isfinite(r2)) and np.max(np.abs(r2)) < norm: good = True; break
        damp *= 0.5
    ls = least(zt, zf, h, b); msgs = []
    for a in (1.0, 0.01):
        w = why(zt + a * step[:n], zf + a * step[n:2*n], h + a * step[2*n:], b)
        if w is None:
            rr = s._reduced(zt + a * step[:n], zf + a * step[n:2*n], h + a * step[2*n:], b, old, dt, False)[0]
            w = "allowed, residual %.3e" % np.max(np.abs(rr))
        msgs.append(w)
    print("%2d  %.3e  %-8s  %.5f (%d) | %s | %s" % (it, norm, "%.1e" % damp if good else "none", ls[0], ls[1], msgs[0], msgs[1]))
    if not good: break
    zt, zf, h = z1, z2, h2
    res, b, J = s._reduced(zt, zf, h, b2, old, dt, True); norm = np.max(np.abs(res))
q = s._section(h, zf - zt, b)
print("\nlast iterate, nodes 90 to 100\nnode  energy line  water surface  velocity head   width   phi    depth   bank")
for j in range(90, 101):
    print("%3d   %.5f     %.5f       %.5f      %7.1f  %.3f  %.3f  %.3f" % (j, zt[j] + q["E"][j], zt[j] + h[j], q["E"][j] - h[j], b[j], q["phi"][j], h[j], (zf - zt)[j]))
