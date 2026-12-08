"""Linearize case E's one-part map Phi_dt(x), x = (z_t, z_f, b), about a saved state
(out/probe_states.npz, key prefix e.g. K256_1), by central differences of the solver's
own Newton solve (common.part, tol 1e-12); h is the algebraic unknown (start guess = the
state's h).

    python lin.py KEY

For dt in (1e-4 yr, 1e-3 yr, 5/256 yr, 5/64 yr): D = dPhi/dx (3n x 3n). The rate's
Jacobian A is estimated as (D - I)/dt at the two short dt; for backward Euler of
dx/dt = f(x), D = (I - dt A)^-1 exactly in the linear limit, so A is also read as
(I - D^-1)/dt. Saves out/lin_KEY.npz, prints the eigenvalues of largest real part."""
import os
import sys
import time
import numpy as np
from common import case_e, part, YR, HERE

key = sys.argv[1]
P = np.load(os.path.join(HERE, "out", "probe_states.npz"))
st = {f: P["%s_%s" % (key, f)] for f in ("z_t", "z_f", "b", "h")}
s = case_e()
n = s._n
x0 = np.concatenate([st["z_t"], st["z_f"], st["b"]])
H = st["z_f"] - st["z_t"]
print("state %s: n = %d, H min %.4g (node %d)" % (key, n, H.min(), int(np.argmin(H))))


def phi(x, dt):
    y = dict(z_t=x[:n], z_f=x[n:2 * n], b=x[2 * n:], h=st["h"])
    zt, zf, b, h, ok, norm = part(s, y, dt)
    return np.concatenate([zt, zf, b]), norm


res = {}
for name, dt_yr in (("e4", 1e-4), ("e3", 1e-3), ("K256", 5 / 256), ("K64", 5 / 64)):
    dt = dt_yr * YR
    t0 = time.perf_counter()
    D = np.zeros((3 * n, 3 * n))
    worst = 0.0
    for k in range(3 * n):
        d = 1e-6 if k < 2 * n else 1e-6 * max(x0[k], 1.0)
        xp, xm = x0.copy(), x0.copy()
        xp[k] += d
        xm[k] -= d
        yp, np_ = phi(xp, dt)
        ym, nm = phi(xm, dt)
        worst = max(worst, np_, nm)
        D[:, k] = (yp - ym) / (2 * d)
    res["D_" + name] = D
    mu = np.linalg.eigvals(D)
    i = np.argsort(-np.abs(mu))[:6]
    print("dt = %g yr: D in %.0f s (worst Newton residual %.2g m); largest |mu|: %s"
          % (dt_yr, time.perf_counter() - t0, worst,
             ", ".join("%.6g%+.4gi (|%.6g|)" % (m.real, m.imag, abs(m)) for m in mu[i])),
          flush=True)
    if dt_yr < 0.01:
        A1 = (D - np.eye(3 * n)) / dt * YR                  # per yr
        A2 = (np.eye(3 * n) - np.linalg.inv(D)) / dt * YR
        res["A1_" + name], res["A2_" + name] = A1, A2
        for lab, A in (("(D-I)/dt", A1), ("(I-D^-1)/dt", A2)):
            lam = np.linalg.eigvals(A)
            j = np.argsort(-lam.real)[:6]
            print("   A = %s: largest Re lambda [1/yr]: %s" % (
                lab, ", ".join("%.5g%+.4gi" % (l.real, l.imag) for l in lam[j])), flush=True)
np.savez(os.path.join(HERE, "out", "lin_%s.npz" % key), x0=x0, **res)
