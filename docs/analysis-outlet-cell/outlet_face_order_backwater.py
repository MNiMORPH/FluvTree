"""Outlet face in an advection-diffusion Exner model (stand-in for a backwater
reach under a given water level; not FluvTree itself).

    z_t = -dq/dx,  q = eps * S + F(h),  S = -dz/dx,  h = WL - z,  F(h) = h**-3,
so transport rises as the water shoals (a pooled reach: bed waves run
downstream) plus a slope (diffusive) part of weight eps. Domain [0, 1]; centers
x_i = (i + 1/2) dx, i = 0..N-1; feed q0 at x = 0; base level a node at x = 1,
one spacing below the last center, with z = z_bl there (dx = 1/(N + 1/2)).
Interior face i+1/2 (the 'centers' rule): S from the difference of the two
centers, F the mean of the two centers' F. Outlet face, options:
  own     F = F(h_{N-1})                       (the node's own section)
  mean    F = (F(h_{N-1}) + F(h_bl))/2          (node and base-level section)
  extrap  F = 1.5 F(h_{N-1}) - 0.5 F(h_{N-2})   (one-sided, upwind-biased)
the slope part always (z_{N-1} - z_bl)/dx.
Measured: z at x = 0.3 and at x = 0.9 (interpolated between centers) at time T
against a fine-grid ('mean') reference; and the volume stored, sum(z) dx.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags

eps = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
T = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2
WL, z_bl = 1.0, 0.0
F = lambda h: h ** -3.0
q0 = 1.5 * F(1.0)                     # feed above the initial capacity: a deposit
z0 = lambda x: 0.05 * (1.0 - x)

def run(N, mode):
    dx = 1.0 / (N + 0.5)
    x = (np.arange(N) + 0.5) * dx
    def rhs(t, z):
        ze = np.append(z, z_bl)
        Fn = F(WL - ze)
        Ff = 0.5 * (Fn[:-1] + Fn[1:])
        if mode == "own":
            Ff[-1] = Fn[N - 1]
        elif mode == "extrap":
            Ff[-1] = 1.5 * Fn[N - 1] - 0.5 * Fn[N - 2]
        q = eps * (ze[:-1] - ze[1:]) / dx + Ff
        qin = np.concatenate(([q0], q[:-1]))
        return (qin - q) / dx
    jac = diags([np.ones(N - 1), np.ones(N), np.ones(N - 1)], [-1, 0, 1])
    sol = solve_ivp(rhs, (0, T), z0(x), method="BDF", rtol=1e-11, atol=1e-13,
                    jac_sparsity=jac)
    zT = sol.y[:, -1]
    return np.array([np.interp(0.3, x, zT), np.interp(0.9, x, zT), zT.sum() * dx])

ref = run(2560, "mean")
print("eps = %g, T = %g, WL = %g, z_bl = %g, F = h^-3, q0 = 1.5 F(1), z0 = 0.05(1-x); "
      "reference N = 2560 'mean': z(0.3) %.6f, z(0.9) %.6f, volume %.6f" % ((eps, T, WL, z_bl) + tuple(ref)))
Ns = (20, 40, 80, 160, 320)
for mode in ("own", "mean", "extrap"):
    E = np.array([np.abs(run(N, mode) - ref) for N in Ns])
    for k, name in enumerate(("z(0.3)", "z(0.9)", "volume")):
        e = E[:, k]
        o = np.log2(e[:-1] / e[1:])
        print("%-6s %-7s errors %s  orders %s" % (mode, name, " ".join("%.2e" % v for v in e),
                                                " ".join("%5.2f" % v for v in o)))
