"""(1) Is the K = 64 map's mu = -3.07 mode real or a difference across a corner? Apply
Phi_dt (dt = 5/64 yr) at x0 +- eps v, v its eigenvector (b max 1 m), for several eps:
(Phi(x0 + eps v) - Phi(x0 - eps v)) / (2 eps) projected on v. Same for the K = 256 map's
leading complex mode (real part, two applications not needed: the quotient on Re v).
(2) (d) The departure K256 - K64 at t = 0.0781 yr against the invariant subspace of A's
eigenvalues with Re > 0 (ordered real Schur form, an orthonormal basis), in variables
(z_t [m], z_f [m], b / 240 [m]: 240 m of width per m of bed, the leading mode's ratio);
a random vector's expected share is dim/396."""
import os
import numpy as np
import scipy.linalg as sl
from common import case_e, part, YR, HERE

key = "K256_4"
L = np.load(os.path.join(HERE, "out", "lin_%s.npz" % key))
P = np.load(os.path.join(HERE, "out", "probe_states.npz"))
x0 = L["x0"]
n = x0.size // 3
st = {f: P["%s_%s" % (key, f)] for f in ("z_t", "z_f", "b", "h")}
s = case_e()


def phi(x, dt):
    zt, zf, b, h, ok, norm = part(s, dict(z_t=x[:n], z_f=x[n:2 * n], b=x[2 * n:], h=st["h"]), dt)
    return np.concatenate([zt, zf, b])


for nm, dt_yr in (("K64", 5 / 64), ("K256", 5 / 256)):
    mu, W = np.linalg.eig(L["D_" + nm])
    i = int(np.argmax(np.abs(mu)))
    v = W[:, i]
    v = v / v[np.argmax(np.abs(v))]
    vr = v.real
    print("%s: mu = %.5g%+.4gi; on Re v, the linear map gives v.(D vr)/v.vr = %.4g" % (
        nm, mu[i].real, mu[i].imag, (vr @ L["D_" + nm] @ vr) / (vr @ vr)))
    p0 = phi(x0, dt_yr * YR)
    for eps in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
        dp = (phi(x0 + eps * vr, dt_yr * YR) - p0) / eps
        dm = (phi(x0 - eps * vr, dt_yr * YR) - p0) / -eps
        print("   eps %.0e (b moves %.0e m): forward %.4g, backward %.4g  [vr.(dPhi)/vr.vr]"
              % (eps, eps, vr @ dp / (vr @ vr), vr @ dm / (vr @ vr)), flush=True)

A = L["A1_e3"]
T, Z, k = sl.schur(A, output="real", sort=lambda x, y: x > 0)
print("A: %d eigenvalues with Re > 0 by the ordered Schur form" % k)
d = np.concatenate([P["K256_4_" + f] - P["K64_1_" + f] for f in ("z_t", "z_f", "b")])
for scale in (240.0, 1.0, 1e4):
    S = np.concatenate([np.ones(2 * n), np.full(n, 1.0 / scale)])
    # orthonormal basis of the invariant subspace in the scaled variables
    Q, _ = np.linalg.qr(S[:, None] * Z[:, :k])
    ds = S * d
    pr = Q @ (Q.T @ ds)
    print("b scaled by 1/%g: share of |d|^2 in the Re>0 subspace %.4f (random: %.4f); "
          "per field |proj|/|d|: z_t %.3f, z_f %.3f, b %.3f" % (
              scale, (pr @ pr) / (ds @ ds), k / d.size,
              *(np.linalg.norm(pr[j * n:(j + 1) * n]) / np.linalg.norm(ds[j * n:(j + 1) * n])
                for j in range(3))))
