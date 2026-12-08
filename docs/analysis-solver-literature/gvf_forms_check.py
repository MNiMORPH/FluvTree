"""Fixed-bed M1 backwater solved all at once (Newton) with three energy-equation forms.

Check for gvf-numerics.md, F7. Not FluvTree code: a wide rectangular channel, Manning friction,
uniform cells, downstream water level given, every node solved simultaneously.

Forms (node 0 is the head, node N the outlet; L is the cell length):
  trapezoid : E[i] - E[i+1] = L (S[i] + S[i+1]) / 2           rows i = 0..N-1
  upstream  : E[i] - E[i+1] = L S[i]                          rows i = 0..N-1
  centered  : E[i-1] - E[i+1] = 2 L S[i]                      rows i = 1..N-1,
              head row E[0] - E[1] = L S[0] (one-sided, as at FluvTree's head)
Forcing test: the same with the bed given a +-1 cm node-to-node alternation; prints how large a
node-to-node alternation of the water surface each form lets through.
Reference: the ODE dh/dx = (S0 - Sf)/(1 - Fr^2) integrated upstream by solve_ivp (rtol 1e-10).

Prints, per form and cell length: largest depth error against the reference, and the
alternating (node-to-node) part of the depth error, measured as max |e[i] - (e[i-1] + e[i+1])/2|
over interior nodes (a smooth error gives ~0; a sawtooth gives ~2x its amplitude).

The trial perturbation test: the Jacobian of each form at the reference solution is applied to an
alternating perturbation of depth, (-1)^i, and to a smooth one, sin(pi x / X); the ratio of
the norms of J v shows how strongly each form "sees" the sawtooth.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

g = 9.81
q = 5.0        # unit discharge, m2/s (assumption for this check)
n = 0.03       # Manning n (assumption)
S0 = 1.5e-4    # bed slope (sand river of the tests)
X = 200e3      # reach length, m
h_out = 7.6    # outlet depth, m (above normal: M1)

hn = (q * n / np.sqrt(S0)) ** 0.6


def Sf(h):
    return (q * n) ** 2 / h ** (10.0 / 3.0)


def E(h, z):
    return z + h + q ** 2 / (2 * g * h ** 2)


def reference(x):
    def rhs(xx, h):
        Fr2 = q ** 2 / (g * h ** 3)
        return (S0 - Sf(h)) / (1 - Fr2)
    sol = solve_ivp(rhs, [X, 0.0], [h_out], rtol=1e-11, atol=1e-12, dense_output=True,
                    method="DOP853")
    return sol.sol(x)[0]


def residual(hfree, form, x, z, L):
    h = np.append(hfree, h_out)
    e = E(h, z)
    s = Sf(h)
    N = len(x) - 1
    if form == "trapezoid":
        return e[:-1] - e[1:] - L * 0.5 * (s[:-1] + s[1:])
    if form == "upstream":
        return e[:-1] - e[1:] - L * s[:-1]
    if form == "centered":
        r = np.empty(N)
        r[0] = e[0] - e[1] - L * s[0]
        r[1:] = e[:-2][:N - 1] - e[2:] - 2 * L * s[1:N]
        return r
    raise ValueError(form)


def jac_times(form, href, x, z, L, v):
    eps = 1e-7
    r0 = residual(href[:-1], form, x, z, L)
    r1 = residual(href[:-1] + eps * v, form, x, z, L)
    return (r1 - r0) / eps


print(f"normal depth {hn:.4f} m, outlet depth {h_out} m, S0 {S0}, q {q} m2/s, n {n}")
for L in (2000.0, 1000.0, 500.0):
    x = np.arange(0.0, X + L / 2, L)
    z = S0 * (X - x)
    href = reference(x)
    kappa = (10.0 / 3.0) * Sf(href) / href / (1 - q ** 2 / (g * href ** 3))
    print(f"\nL = {L:.0f} m, N = {len(x) - 1} cells; L*kappa from {L * kappa.min():.4f} "
          f"to {L * kappa.max():.4f}; smallest drop of E per cell {np.min(-np.diff(E(href, z))):.4f} m")
    m = len(x) - 1
    alt = (-1.0) ** np.arange(m)
    smooth = np.sin(np.pi * x[:-1] / X)
    for form in ("trapezoid", "upstream", "centered"):
        sol, info, ier, msg = fsolve(residual, href[:-1].copy() + 0.0, args=(form, x, z, L),
                                     full_output=True, xtol=1e-13)
        h = np.append(sol, h_out)
        err = h - href
        sawtooth = np.max(np.abs(err[1:-1] - 0.5 * (err[:-2] + err[2:])))
        Ja = np.linalg.norm(jac_times(form, href, x, z, L, alt)) / np.linalg.norm(alt)
        Js = np.linalg.norm(jac_times(form, href, x, z, L, smooth)) / np.linalg.norm(smooth)
        # Forcing test: the bed given a node-to-node alternation of +-1 cm; how much of it
        # reaches the water surface (alternating part of h + z relative to the smooth-bed solution)?
        zalt = z + 0.01 * (-1.0) ** np.arange(len(x))
        sol2, _, ier2, _ = fsolve(residual, sol.copy(), args=(form, x, zalt, L), full_output=True,
                                  xtol=1e-13)
        eta = np.append(sol2, h_out) + zalt - (h + z)
        eta_alt = np.max(np.abs(eta[1:-1] - 0.5 * (eta[:-2] + eta[2:]))) / 2
        print(f"  {form:10s} bed sawtooth 1 cm -> water-surface sawtooth {eta_alt * 100:.3f} cm"
              f" (converged={ier2 == 1})")
        print(f"  {form:10s} converged={ier == 1}  max|h - h_ref| = {np.max(np.abs(err)):.3e} m"
              f"  alternating part = {sawtooth:.3e} m  |J alt|/|alt| = {Ja:.3e}"
              f"  |J smooth|/|smooth| = {Js:.3e}")
