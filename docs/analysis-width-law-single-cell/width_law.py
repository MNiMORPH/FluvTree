"""The width equation alone, on one cell at fixed flow (plan, stage 1, first trial).

    db/dt = W - N                                   (DESIGN-evolving-channel.md, Sect. 6)
    W = 2 k_w (min(h, H) / H) max(tau_beta - tau_c, 0)
    N = k_n [q_s(tau_b) - q_s(tau_beta)] / (4 (1 - lambda_p) H)
    tau_b = rho g h S,   tau_beta = tau_b / (1 + epsilon)

Setting: the gravel test river (tests/test_evolving_channel.py: D = 0.03 m,
Q = 100 m3/s), normal flow at a fixed slope S = 0.005, the whole discharge in a
rectangular channel of width b (wide-channel resistance, the closure's
coefficient), bank height equal to the flow depth (H = h). Nothing else evolves.
The closure's equilibrium width is used here only as the yardstick.

k_n = 8 Xi (the default). Predictions being tested:
  (a) with k_n = 0 the width relaxes to the closure's width with the time
      T_w = b / (2 m k_w tau_c), m = 3/5 (tau ~ h ~ b**(-3/5));
  (b) with k_n = 8 Xi the equilibrium sits at a bank stress above threshold by
      about zeta_dot / U_w (first order), zeta_dot = Xi q_s / ((1 - lambda_p) h),
      U_w = k_w tau_c.
Integration: scipy solve_ivp, LSODA, rtol 1e-10. Times in years of continuous flow.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
from fluvtree.closures.gravel import GravelClosure

YR = 365.25 * 86400.0
c = GravelClosure(D=0.03)
Q, S = 100.0, 0.005
K = c._resistance_coefficient()
lam, eps, rho, g = c.lambda_p, c.epsilon, c.rho, c.g
tau_c = c.tau_star_c * (c.rho_s - c.rho) * g * c.D
b_eq = float(c.channel_width(Q, S))
h_eq = float(c.channel_depth(S))
print(f"gravel: D = {c.D} m, Q = {Q} m3/s, S = {S}; tau_c = {tau_c:.4f} Pa; "
      f"closure width {b_eq:.3f} m, depth {h_eq:.4f} m")

def depth(b):
    return (Q / (K * b * S ** 0.5)) ** 0.6

def rates(b, k_w, k_n):
    h = depth(b); H = h
    tau_b = rho * g * h * S
    tau_beta = tau_b / (1 + eps)
    W = 2 * k_w * max(tau_beta - tau_c, 0.0)
    dq = c._unit_sediment_discharge(h, S) - c._unit_sediment_discharge(h / (1 + eps), S)
    N = k_n * float(dq) / (4 * (1 - lam) * H)
    return W, N, tau_beta

def integrate(b0, k_w, k_n, t_end_yr, n=400):
    f = lambda t, y: [(lambda WN: WN[0] - WN[1])(rates(y[0], k_w, k_n))]
    t = np.linspace(0, t_end_yr * YR, n)
    sol = solve_ivp(f, (0, t[-1]), [b0], method="LSODA", t_eval=t, rtol=1e-10, atol=1e-10)
    return sol.t / YR, sol.y[0]

print("\n(a) widening alone (k_n = 0), started 1 % narrower than the closure's width")
print(f"{'k_w [m/(Pa s)]':>15} {'T_w predicted [yr]':>19} {'e-folding measured [yr]':>24} {'final b / closure':>18}")
for k_w in (1.142e-9, 1.142e-7, 1.659e-6):
    Tw = b_eq / (2 * 0.6 * k_w * tau_c) / YR
    t, b = integrate(0.99 * b_eq, k_w, 0.0, 8 * Tw)
    d = b_eq - b
    i = np.argmax(d < d[0] / np.e)
    te = np.interp(d[0] / np.e, d[i - 1:i + 1][::-1], t[i - 1:i + 1][::-1])
    print(f"{k_w:>15.4g} {Tw:>19.5g} {te:>24.5g} {b[-1] / b_eq:>18.6f}")

print("\n(b) widening and narrowing, k_n = 8 Xi: the equilibrium (root of W = N)")
print(f"{'Xi':>7} {'k_w':>10} {'b_eq / closure':>15} {'bank stress excess':>19} {'zeta_dot/U_w (1st order)':>25}")
for Xi in (1.0, 0.15, 0.0545, 0.0344, 0.004):
    for k_w in (1.142e-7, 1.659e-6, 4.880e-4):
        k_n = 8 * Xi
        F = lambda b: (lambda WN: WN[0] - WN[1])(rates(b, k_w, k_n))
        lo, hi = 1e-3 * b_eq, b_eq
        if F(lo) * F(hi) > 0:
            print(f"{Xi:>7} {k_w:>10.4g}  no root between {lo:.3g} and {hi:.4g} m"); continue
        br = brentq(F, lo, hi, xtol=1e-12)
        W, N, tb = rates(br, k_w, k_n)
        zeta = Xi * float(c._unit_sediment_discharge(h_eq, S)) / ((1 - lam) * h_eq)
        print(f"{Xi:>7} {k_w:>10.4g} {br / b_eq:>15.5f} {tb / tau_c - 1:>19.5g} {zeta / (k_w * tau_c):>25.5g}")

print("\n(c) a channel that starts too wide (k_w = 1.659e-6, Xi = 0.0545, k_n = 8 Xi), after 1,000 yr")
print(f"{'start b / closure':>18} {'end b / closure':>16} {'bed Shields / critical at start':>32}")
for f0 in (0.5, 1.1, 1.3, 1.5, 2.0):
    t, b = integrate(f0 * b_eq, 1.659e-6, 8 * 0.0545, 1000.0)
    sh = depth(f0 * b_eq) * S / (c.R * c.D) / c.tau_star_c
    print(f"{f0:>18.2f} {b[-1] / b_eq:>16.5f} {sh:>32.4f}")
