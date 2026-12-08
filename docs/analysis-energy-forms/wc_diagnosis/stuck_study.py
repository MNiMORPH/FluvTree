"""At the state where a replayed solve stalled (stuck_*.npz from replay.py --save):
(a) the head cells' sections and face quantities; (b) the residual along the
Newton direction, res(x + t p), against the linear model (1 - t) res that an
exact Jacobian gives; (c) the Jacobian against central differences.
Args: stuck.npz [law rule kappa].  Run: timeout 120 python stuck_study.py stuck_wc_law_k0_y2_s12.npz"""
import sys
import numpy as np
from scipy.sparse.linalg import spsolve
from common import make, YR
f = sys.argv[1]
law, rule, kappa = (sys.argv[2], sys.argv[3], float(sys.argv[4])) if len(sys.argv) > 4 else ("wilcock_crowe", "law", 0.0)
NC = 8
s = make(law, rule, kappa); st = np.load(f); n = s._n; dt = float(st["dt"])
s.z_t, s.z_f, s.b, s.h = (st[k].copy() for k in ("zt_old", "zf_old", "b_old", "h_old"))
s._closed = st["closed"].copy(); s._closed_fixed = s._closed.copy()
old = (s.z_t, s.z_f, s.b)
zt, zf, h, b = (st[k].copy() for k in ("zt", "zf", "h", "b"))
c = s.closure
def R(x, jac=False, bguess=None):
    return s._reduced(x[:n], x[n:2*n], x[2*n:], b if bguess is None else bguess, old, dt, jac)
x0 = np.concatenate([zt, zf, h])
res, b0, J = R(x0, True)
print("input %s; law %s face %s kappa %g; dt %.5g yr; max|res| %.3e m at %s%d" % (f, law, rule, kappa, dt / YR, np.max(np.abs(res)), "TFG"[int(np.argmax(np.abs(res))) // n], int(np.argmax(np.abs(res))) % n))
H = zf - zt; q = s._section(h, H, b0)
tr = 0.036
tau = q["Rc"] * q["S_channel"] / (c.R * c.D)
over = h - np.maximum(H, 0)
sf, _ = s._faces(h, H, b0, q, s._face_slope(zt, q))
print("\n(a) cells 0..%d. phi = Shields stress / reference stress 0.036 (kink of Wilcock and Crowe at 1.35); over = h - H [m] (floodplain wet where > 0)" % (NC - 1))
print("cell |   h      H      b     b_old   over   | phi_cell | Qc cell  Qf cell | Qc face  Qf face | face/own (Qc+Qf) | b at floor 2H?")
for j in range(NC):
    print("%3d  | %.4f %.4f %7.3f %7.3f %+.4f | %.4f | %.3e %.3e | %.3e %.3e | %.4f | %s" % (
        j, h[j], H[j], b0[j], s.b[j], over[j], tau[j] / tr, q["Qc"][j], q["Qf"][j], sf["Qc"][j], sf["Qf"][j],
        (sf["Qc"][j] + sf["Qf"][j]) / (q["Qc"][j] + q["Qf"][j]), b0[j] <= 2 * H[j] * (1 + 1e-9)))
print("supply at head %.4e m3/s" % s._supply[0])
p = spsolve(J, -res)
print("\n(b) residual along the Newton direction p (max|p| %.3e m): t | max|res(x+tp)| | max|res(x+tp) - (1-t) res(x)| (zero for an exact Jacobian and a linear system) | row of that max | that / (t max|J p|)" % np.max(np.abs(p)))
for t in (1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0):
    r2 = R(x0 + t * p)[0]
    if r2 is None: print("%.0e refused" % t); continue
    dev = r2 - (1 - t) * res; k = int(np.argmax(np.abs(dev)))
    print("%.0e | %.6e | %.3e | %s%d | %.3e" % (t, np.max(np.abs(r2)), np.max(np.abs(dev)), "TFG"[k // n], k % n, np.max(np.abs(dev)) / (t * np.max(np.abs(res)))))
print("\n(c) Jacobian against central differences, columns of cells 0..%d (z_t, z_f, h): step eps [m] | max|J - D| over those columns | its row, column | J there | D there | max|J| of those columns" % (NC - 1))
Jd = J.toarray()
cols = [blk * n + j for blk in range(3) for j in range(NC)]
for eps in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
    D = np.zeros((3 * n, len(cols)))
    for m, col in enumerate(cols):
        e = np.zeros(3 * n); e[col] = eps
        D[:, m] = (R(x0 + e)[0] - R(x0 - e)[0]) / (2 * eps)
    diff = np.abs(Jd[:, cols] - D); r_, m_ = np.unravel_index(np.argmax(diff), diff.shape)
    print("%.0e | %.3e | row %s%d, col %s%d | %.4e | %.4e | %.3e" % (eps, diff.max(), "TFG"[r_ // n], r_ % n, ("zt", "zf", "h")[cols[m_] // n], cols[m_] % n, Jd[r_, cols[m_]], D[r_, m_], np.max(np.abs(Jd[:, cols]))))
    if eps == 1e-6: Dkeep = D.copy()
# one-sided differences at the worst entry: a kink shows as left != right
diff = np.abs(Jd[:, cols] - Dkeep)
print("\nworst 6 entries at eps 1e-6: row, col | J | central | forward | backward")
for flat in np.argsort(diff.ravel())[::-1][:6]:
    r_, m_ = np.unravel_index(flat, diff.shape); col = cols[m_]; e = np.zeros(3 * n); e[col] = 1e-6
    fw = (R(x0 + e)[0][r_] - res[r_]) / 1e-6; bw = (res[r_] - R(x0 - e)[0][r_]) / 1e-6
    print("row %s%d, col %s%d | %.5e | %.5e | %.5e | %.5e" % ("TFG"[r_ // n], r_ % n, ("zt", "zf", "h")[col // n], col % n, Jd[r_, col], Dkeep[r_, m_], fw, bw))
print("\ncondition number (2-norm) of J: %.3e" % np.linalg.cond(Jd))
