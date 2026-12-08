"""Order of accuracy of the outlet face in a finite-volume Exner model.

Model problem (stand-in for FluvTree's outlet cell, not FluvTree itself):
    z_t = -dq/dx,  q = K(x) * S**n,  S = -dz/dx,
the domain is [0, 1]; nodes x_i = (i + 1/2) dx (i = 0..N-1), each the center
of a cell of length dx; the feed q0 enters at the face x = 0; the base level is
a Dirichlet node at x = 1, one full spacing dx below the last node, z = 0, so
dx = 1/(N + 1/2).
Interior face i+1/2: S = (z_i - z_{i+1})/dx, K = (K_i + K_{i+1})/2 (mean of the
two sections, as FluvTree's interior faces). Outlet face N-1/2, options:
  own    K = K_{N-1}                  (the node's own section: FluvTree now)
  mean   K = (K_{N-1} + K_N)/2        (node and base-level section)
  extrap K = 1.5 K_{N-1} - 0.5 K_{N-2} (one-sided, no base-level section)
  ownS   K = K_{N-1} and S = (z_{N-2} - z_{N-1})/dx, the node's own slope taken
         from upstream, so the outlet flux no longer sees the base level
K(x) varies in x so that the section at a face differs from the node's.
Measured: z at x = 0.3 (linear interpolation between centers) at time T,
against a fine-grid reference.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

n, q0 = 1.5, 1.0
T = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
K = lambda x: 1.0 + 2.0 * x            # section property along x
z0 = lambda x: 0.2 * (1.0 - x)         # initial bed (consistent with z=0 at x=1)

def run(N, mode):
    dx = 1.0 / (N + 0.5)
    x = (np.arange(N) + 0.5) * dx
    Kn = K(np.append(x, 1.0))
    Kf = 0.5 * (Kn[:-1] + Kn[1:])       # faces i+1/2, i = 0..N-1
    if mode in ("own", "ownS"):
        Kf[-1] = Kn[N - 1]
    elif mode == "extrap":
        Kf[-1] = 1.5 * Kn[N - 1] - 0.5 * Kn[N - 2]
    elif mode == "exact":
        Kf[-1] = K(1.0 - 0.5 * dx)
    def rhs(t, z):
        ze = np.append(z, 0.0)
        S = np.maximum((ze[:-1] - ze[1:]) / dx, 0.0)
        if mode == "ownS":
            S[-1] = max((z[-2] - z[-1]) / dx, 0.0)
        q = Kf * S ** n
        qin = np.concatenate(([q0], q[:-1]))
        return (qin - q) / dx
    from scipy.sparse import diags
    jac = diags([np.ones(N - 1), np.ones(N), np.ones(N - 1)], [-1, 0, 1])
    sol = solve_ivp(rhs, (0, T), z0(x), method="BDF", rtol=1e-11, atol=1e-13,
                    jac_sparsity=jac)
    return np.interp(0.3, x, sol.y[:, -1])

ref = run(2560, "mean")
print("n = %g, q0 = %g, T = %g, K = 1 + 2x, z0 = 0.2(1-x); reference: N=2560, 'mean'" % (n, q0, T))
print("error of z(0.3, T) against the reference; order = log2(e_N / e_2N)")
for mode in ("own", "mean", "extrap", "exact", "ownS"):
    errs = []
    for N in (20, 40, 80, 160, 320):
        errs.append(abs(run(N, mode) - ref))
    orders = [np.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)]
    print("%-7s errors %s  orders %s" % (mode, " ".join("%.3e" % e for e in errs),
                                         " ".join("%.2f" % o for o in orders)))
