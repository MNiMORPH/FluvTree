"""Replay one saved Newton solve with instruments: per iteration the residual
norm, where it sits (block: T whole-cell balance, F floodplain balance, G
energy; cell), the damping taken, and why trial states were turned down.
Args: state.npz [law rule kappa] [max_iter].
Run: timeout 120 python replay.py state_wc_law_k0_y2_s9.npz"""
import sys
import numpy as np
from common import make, restore, YR
f = sys.argv[1]
law, rule, kappa = (sys.argv[2], sys.argv[3], float(sys.argv[4])) if len(sys.argv) > 4 else ("wilcock_crowe", "law", 0.0)
max_iter = int(sys.argv[5]) if len(sys.argv) > 5 else 50
from scipy.sparse.linalg import spsolve
s = make(law, rule, kappa); st = np.load(f); dt = restore(s, st); n = s._n
print("input %s; law %s, face %s, kappa %g; dt %.5g yr; cells without channel %d" % (f, law, rule, kappa, dt / YR, int(s._closed.sum())))
print("columns: it | max|res| [m] | block,cell of max | max|res| per block T,F,G | damp accepted | trials: tried, refused(None), h<=0 or bank<=0, not lower | max|step| zt,zf,h [m] at cell")
def where(res):
    k = int(np.argmax(np.abs(res))); return "TFG"[k // n] + "%d" % (k % n)
def run(s, dt, tol=1e-6, verbose=True):
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy(); old = (s.z_t, s.z_f, s.b)
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    if res is None: print("first state refused"); return None
    norm = np.max(np.abs(res)); hist = []
    for k in range(max_iter):
        if norm < tol: break
        step = spsolve(J, -res); damp = 1.0; improved = False; tried = refused = geom = notlower = 0
        for _ in range(30):
            tried += 1
            zt2, zf2, h2 = zt + damp * step[:n], zf + damp * step[n:2*n], h + damp * step[2*n:]
            if np.all(h2 > 0) and np.all((zf2 - zt2)[~s._closed_fixed] > 0):
                res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
                if res2 is None or not np.all(np.isfinite(res2)): refused += 1
                elif np.max(np.abs(res2)) < norm: improved = True; break
                else: notlower += 1
            else: geom += 1
            damp *= 0.5
        bl = [np.max(np.abs(res[j*n:(j+1)*n])) for j in range(3)]
        ks = [int(np.argmax(np.abs(step[j*n:(j+1)*n]))) for j in range(3)]
        hist.append((k, norm, where(res), damp if improved else 0.0))
        if verbose: print("%2d | %.3e | %s | %.2e %.2e %.2e | %.3g | %d %d %d %d | %.2e@%d %.2e@%d %.2e@%d" % (
            k, norm, where(res), *bl, damp if improved else 0.0, tried, refused, geom, notlower,
            abs(step[ks[0]]), ks[0], abs(step[n+ks[1]]), ks[1], abs(step[2*n+ks[2]]), ks[2]))
        if not improved: break
        zt, zf, h = zt2, zf2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        if res is None: print("state refused with Jacobian"); break
        norm = np.max(np.abs(res))
    print("end: iterations %d, max|res| %.3e, converged %s" % (k if norm < tol else len(hist), norm, norm < tol))
    return dict(zt=zt, zf=zf, h=h, b=b, res=res, J=J, hist=hist, old=old)
if __name__ == "__main__":
    out = run(s, dt)
    if out is not None and "--save" in sys.argv:
        np.savez(f.replace("state_", "stuck_"), zt=out["zt"], zf=out["zf"], h=out["h"], b=out["b"], zt_old=s.z_t, zf_old=s.z_f, b_old=s.b, h_old=s.h, closed=s._closed, dt=dt)
