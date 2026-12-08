"""At the stalled state of diag_fail.py (route term): the Newton step, the rows along it, and the
Jacobian against central differences there.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow python diag_scan.py [terms]"""
import sys, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
warnings.simplefilter("ignore")
import measure as M
terms = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("route",)
s = M.make("level", 0.5, None, None, True)
s._exchange_terms = terms
log = []
orig = s._energy_rows_two
def rows(zt, zf, h, sig, b, partials=False):
    G, J = orig(zt, zf, h, sig, b, partials)
    if partials:
        log.append((h.copy(), sig.copy()))
    return G, J
s._energy_rows_two = rows
try:
    s.solve_flow(stability_floor=None, friction_fit=None, store=False)
except RuntimeError as e:
    print(e)
h, sig = log[-1]
s._energy_rows_two = orig
s._friction_fit, s._outlet_fit, s._energy_floor = None, False, None
n = s._n
G, J = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b, True)
J = J.toarray()
v = np.concatenate([h, sig])
Jn = np.zeros_like(J)
for c in range(2 * n):
    d = 1e-7 * abs(v[c]) + 1e-12
    vp, vm = v.copy(), v.copy(); vp[c] += d; vm[c] -= d
    Jn[:, c] = (s._energy_rows_two(s.z_t, s.z_f, vp[:n], vp[n:], s.b)[0]
                - s._energy_rows_two(s.z_t, s.z_f, vm[:n], vm[n:], s.b)[0]) / (2 * d)
err = np.abs(J - Jn)
r, c = np.unravel_index(np.argmax(err), err.shape)
print("max |J - Jn| %.3e at row %d col %d (J %.4e Jn %.4e); max|J| %.3e; cond %.3e" % (
    err.max(), r, c, J[r, c], Jn[r, c], np.abs(J).max(), np.linalg.cond(J)))
step = np.linalg.solve(J, -G)
for a in (1.0, 0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
    w = v + a * step
    G2 = s._energy_rows_two(s.z_t, s.z_f, w[:n], w[n:], s.b)[0]
    print("damp %.0e max|G| %.6e (from %.6e) row %d  lin pred %.6e" % (
        a, np.max(np.abs(G2)), np.max(np.abs(G)), np.argmax(np.abs(G2)), np.max(np.abs(G * (1 - a)))))
print("h", np.array2string(h, precision=4))
print("H", np.array2string(s.z_f - s.z_t, precision=4))
print("step h", np.array2string(step[:n], precision=3))
