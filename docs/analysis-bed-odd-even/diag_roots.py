"""Is the one-step odd-even bed of the light Y one root of the backward-Euler step among several?
The step of 0.1 yr from the solver's normal-flow start (old state), divided channel, taken as ONE
part (no march), by the solver's damped Newton (a copy of `_newton` whose first iterate is given):
  from the old state (what `_newton` does);
  from the end of the same 0.1 yr taken in 200 steps (the step-converged answer);
  from the end of the one-step run (the march's 4-5 parts).
Printed: converged or not, the residual, dz_t at nodes 4-9, and the depth over the banks.
Run: python diag_roots.py
"""
import warnings
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from reach import YR, oe_amp
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
DT = 0.1 * YR


def newton_from(s, guess, dt, tol=1e-6, max_iter=200):
    """`_newton` of the divided channel with the first iterate `guess` = (zt, zf, h)."""
    n = s._n
    s._take_state()
    s._sources = s._read_sources(None)
    if s._closed is None:
        s._closed = (s.z_f - s.z_t) <= 0.0
    s._closed_fixed = s._closed.copy()
    zt, zf, h = (a.copy() for a in guess)
    if s._floor_anchor_rule == "last":
        s._floor_anchor = s.h.copy()
    h_ref = s._depth_scale()
    eta = h / h_ref
    columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
    old = (s.z_t, s.z_f, s.b)
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    norm = np.max(np.abs(res))
    k = 0
    for k in range(max_iter):
        if norm < tol:
            break
        step = spsolve((J @ columns).tocsc(), -res)
        damp, improved = 1.0, False
        for _ in range(30):
            zt2, zf2, eta2 = zt + damp * step[:n], zf + damp * step[n:2 * n], eta + damp * step[2 * n:]
            h2 = h_ref * eta2
            if np.all(eta2 > 0) and np.all((zf2 - zt2)[~s._closed_fixed] > 0):
                res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
                if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                    improved = True
                    break
            damp *= 0.5
        if not improved:
            break
        zt, zf, eta, h = zt2, zf2, eta2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        norm = np.max(np.abs(res))
    return zt, zf, h, b, norm < tol, norm, k


def ends(fit):
    out = {}
    for N in (1, 200):
        net, s = Y.build("divided")
        s._friction_fit = fit
        for _ in range(N):
            s.evolve(1, DT / N)
        out[N] = (s.z_t.copy(), s.z_f.copy(), s.h.copy())
    return out


if __name__ == "__main__":
    print(__doc__)
    for fit in (None, 10.0 / 3.0):
        e = ends(fit)
        net, s0 = Y.build("divided")
        start = (s0.z_t.copy(), s0.z_f.copy(), s0.h.copy())
        for name, g in (("old state", start), ("200-step end", e[200]), ("one-step (march) end", e[1])):
            net, s = Y.build("divided")
            s._friction_fit = fit
            zt, zf, h, b, ok, norm, k = newton_from(s, g, DT)
            print("fit %-5s from %-21s converged %-5s |res| %.1e (%3d it)  dz_t 4-9 %s  y 4-9 %s  oe %+.4f" % (
                fit and "10/3", name, ok, norm, k, (zt - start[0])[4:10], (h - zf + zt)[4:10],
                oe_amp(zt - start[0], np.arange(5, 10))))
