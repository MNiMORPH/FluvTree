"""One saved solve, iteration by iteration: the head cells' bank height and
width (is the width at its least value 2H?), the width-ratio factor of the
face below cell 1, the face/own load there, and at chosen iterations the
Jacobian against central differences and the residual along the Newton
direction. Args: state.npz variant its(comma list for the Jacobian check).
Run: timeout 300 python trace_iter.py state_wc_law_k0_y2_s12.npz base 5,12,20"""
import sys
import numpy as np
from scipy.sparse.linalg import spsolve
from common import make, restore, YR
from variants import install, VARIANTS
f, name = sys.argv[1], sys.argv[2]; chk = [int(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else []
s = make(); st = np.load(f); dt = restore(s, st); install(s, *VARIANTS[name]); n = s._n; NC = 6
old = (s.z_t, s.z_f, s.b); zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True); norm = np.max(np.abs(res))
tr = 0.036; c = s.closure
print("input %s, variant %s, dt %.5g yr" % (f, name, dt / YR))
print("it | max|res| at | damp | H0 [m]   b0 [m]   b0/(2 H0) | H1    b1 | (b2/b0)^.25 | face/own cells 0,1,2 | phi cells 0,1,2 | yF<0 at faces 0..5 | cond(J)")
def R(x, bb, jac=False): return s._reduced(x[:n], x[n:2*n], x[2*n:], bb, old, dt, jac)
for k in range(50):
    if norm < 1e-6: break
    step = spsolve(J, -res); damp = 1.0; ok = False
    for _ in range(30):
        zt2, zf2, h2 = zt + damp * step[:n], zf + damp * step[n:2*n], h + damp * step[2*n:]
        if np.all(h2 > 0) and np.all((zf2 - zt2)[~s._closed_fixed] > 0):
            r2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
            if r2 is not None and np.all(np.isfinite(r2)) and np.max(np.abs(r2)) < norm: ok = True; break
        damp *= 0.5
    H = zf - zt; q = s._section(h, H, b); sf, _ = s._faces(h, H, b, q, s._face_slope(zt, q))
    fo = (sf["Qc"] + sf["Qf"]) / (q["Qc"] + q["Qf"]); phi = q["Rc"] * q["S_channel"] / (c.R * c.D) / tr
    over = h - np.maximum(H, 0); yF = np.r_[0.5 * (over[0] + over[1]), over[1:-1] + 0.25 * (over[2:] - over[:-2])]
    kq = int(np.argmax(np.abs(res)))
    print("%2d | %.3e %s%d | %.2g | %.3e %.3e %.3f | %.3f %.2f | %.3f | %.3g %.3g %.3g | %.3f %.3f %.3f | %s | %.2e" % (
        k, norm, "TFG"[kq // n], kq % n, damp if ok else 0, H[0], b[0], b[0] / (2 * H[0]), H[1], b[1], (b[2] / b[0]) ** 0.25, fo[0], fo[1], fo[2], phi[0], phi[1], phi[2],
        "".join("-" if v < 0 else "+" for v in yF[:6]), np.linalg.cond(J.toarray())), flush=True)
    if k in chk:
        x0 = np.concatenate([zt, zf, h]); Jd = J.toarray(); cols = [blk * n + j for blk in range(3) for j in range(NC)]
        for eps in (1e-5, 1e-6, 1e-7):
            D = np.zeros((3 * n, len(cols)))
            for m, col in enumerate(cols):
                e = np.zeros(3 * n); e[col] = eps; D[:, m] = (R(x0 + e, b)[0] - R(x0 - e, b)[0]) / (2 * eps)
            diff = np.abs(Jd[:, cols] - D); r_, m_ = np.unravel_index(np.argmax(diff), diff.shape); col = cols[m_]
            e = np.zeros(3 * n); e[col] = eps; fw = (R(x0 + e, b)[0][r_] - res[r_]) / eps; bw = (res[r_] - R(x0 - e, b)[0][r_]) / eps
            print("     Jacobian check, columns of cells 0..%d, eps %.0e m: max|J - central| %.3e (max|J| %.3e) at row %s%d col %s%d: J %.5e, central %.5e, forward %.5e, backward %.5e" % (
                NC - 1, eps, diff.max(), np.max(np.abs(Jd[:, cols])), "TFG"[r_ // n], r_ % n, ("zt", "zf", "h")[col // n], col % n, Jd[r_, col], D[r_, m_], fw, bw))
        for t in (1e-6, 1e-4, 1e-2, 1e-1):
            r2 = R(x0 + t * step, b)[0]
            if r2 is not None: print("     along the Newton step, t %.0e: max|res(x + t p) - (1 - t) res| / (t max|res|) = %.3e" % (t, np.max(np.abs(r2 - (1 - t) * res)) / (t * norm)))
    if not ok: print("line search exhausted"); break
    zt, zf, h = zt2, zf2, h2
    res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
    if res is None: print("refused"); break
    norm = np.max(np.abs(res))
print("end: max|res| %.3e" % norm)
