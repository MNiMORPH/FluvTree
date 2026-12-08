"""
Step 1: the split's relaxation length lambda, three ways, on the code's own two-flow rows.

(a) FORMULA (the main session's): lambda_F = [phi Fr_c^2 h_c + (1 - phi) Fr_f^2 h_f] / (2 S)
    = [phi u_c^2 + (1 - phi) u_f^2] / (2 g S), at the equal-friction-slope split of depth h.
(b) LINEARIZED (exact eigenvalue of the code's continuous rows): d(z_t + l_p)/dx = -S_p for p = c, f,
    on a uniform bed, linearized about uniform flow at depth h in the state (h, sigma):
    M dy/dx = -N y, M = d(l_c, l_f)/d(h, sigma), N = d(S_c, S_f)/d(h, sigma), from `_parts_two`
    (its exact derivatives). Eigenvalues mu of -M^-1 N; the negative one is the split's mode,
    lambda_E = -1 / mu (decay downstream); the positive one the backwater, 1 / mu (decay upstream).
(c) MEASURED: a long uniform two-flow reach (gravel section of tests/mixed_regime_cases.py: channel
    100 m, banks 0.5 m, slope of in-bank Froude 0.3), cells dx = lambda_E / 20, the valley 150 m wide
    above node 20 and 300 m from there on (a step, which puts the split out of equilibrium), normal flow
    at base level, solve_flow(flow_parts="two", stability_floor=None, friction_fit=None). The
    departure d_j = phi_j - phi_end below the step decays by a ratio rho per cell; with the constant
    weight 1/2 (trapezoid) rho = (1 - r/2) / (1 + r/2), so r = 2 (1 - rho) / (1 + rho) and
    lambda_M = dx / r (median over the cells where d is between 1e-2 and 1e-7 of its first value).
Stages: depth over the banks y = 0.01 to 3 m (Q set to normal flow at that depth); Debord off and on.
Run: PYTHONPATH=../../src:../../tests python lambda_check.py
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

S0 = C.slope_for_froude(0.3)
H, b, BV = 0.5, C.B0, C.VALLEY


def make(x, B, Q, debord):
    zt = S0 * (x[-1] + (x[1] - x[0]) - x)
    end = float(x[-1] + (x[1] - x[0]))
    nw = build_network([[]], [[]], x=[x], z=[zt + H], Q=[np.full(x.size, Q)], B=[np.asarray(B, float)],
                       x_bl=end, z_bl=H, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(x.size, b))
    nw.set_segment_field(0, "thalweg", zt)
    return EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", g=C.G,
                                 floodplain_interaction="debord" if debord else None,
                                 water_level="normal", flow_parts="two")


def one(v):
    return np.array([float(v)])


def section(s, h, Bv=BV):
    """Discharge of normal flow at depth h, and the equal-slope state's quantities."""
    g = s._geometry_two(one(h), one(H), one(b), one(Bv))
    Kt = g["K_c"][0] + g["K_f"][0]
    Q = Kt * np.sqrt(S0)
    sig = Q / Kt
    p = s._parts_two(one(h), one(sig), one(H), one(b), one(Q), one(Bv))
    phi = p["Qf"][0] / Q
    uc = p["Qc"][0] / (b * h)
    uf = np.sqrt(g["g2"][0]) * sig
    lamF = (phi * uc ** 2 + (1 - phi) * uf ** 2) / (2 * s.g * S0)
    M = np.array([[p["dlc_dh"][0], p["dlc_ds"][0]], [p["dlf_dh"][0], p["dlf_ds"][0]]])
    N = np.array([[p["dSc_dh"][0], p["dSc_ds"][0]], [0.0, p["dSf_ds"][0]]])
    mu = np.linalg.eigvals(-np.linalg.solve(M, N))
    mu = np.sort(mu.real)
    Fr_c = uc / np.sqrt(s.g * h)
    Fr_f = uf / np.sqrt(s.g * (h - H))
    return dict(Q=Q, phi=phi, lamF=lamF, lamE=-1.0 / mu[0], lbw=1.0 / mu[1], Fr_c=Fr_c, Fr_f=Fr_f)


def measure(debord, y, lamE):
    dx = lamE / 20.0
    n = 400
    x = np.arange(n) * dx
    B = np.where(np.arange(n) < 20, 150.0, BV)
    s0 = make(x, B, 1.0, debord)
    Q = section(s0, H + y)["Q"]
    s = make(x, B, Q, debord)
    o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    phi = o["floodplain_share"]
    d = phi[20:] - phi[-1]
    a = np.abs(d)
    k = np.flatnonzero((a < 1e-2 * a[0]) & (a > 1e-7 * a[0]))
    k = k[k + 1 < d.size]
    rho = d[k + 1] / d[k]
    r = 2 * (1 - rho) / (1 + rho)
    return dx / np.median(r), np.ptp(dx / r) / np.median(dx / r), s.last_flow_iterations, d[0]


if __name__ == "__main__":
    print(__doc__)
    print("S0 = %.6g" % S0)
    for debord in (False, True):
        print("\nDebord", "on" if debord else "off")
        print("%8s %9s %7s %7s %7s %10s %10s %10s %8s %10s %9s" % (
            "y [m]", "Q", "phi", "Fr_c", "Fr_f", "lam_F", "lam_E", "lam_M", "M spread", "lam_bw",
            "F/E - 1"))
        x0 = np.arange(3) * 10.0
        s = make(x0, np.full(3, BV), 1.0, debord)
        for y in (0.01, 0.03, 0.1, 0.3, 1.0, 1.5, 3.0):
            q = section(s, H + y)
            try:
                lm, spread, it, d0 = measure(debord, y, q["lamE"])
            except Exception as e:
                lm, spread = np.nan, np.nan
                print("  measure failed:", e)
            print("%8.3f %9.2f %7.4f %7.4f %7.4f %10.4g %10.4g %10.4g %8.1e %10.4g %9.2e" % (
                y, q["Q"], q["phi"], q["Fr_c"], q["Fr_f"], q["lamF"], q["lamE"], lm, spread, q["lbw"],
                q["lamF"] / q["lamE"] - 1))
        sys.stdout.flush()
