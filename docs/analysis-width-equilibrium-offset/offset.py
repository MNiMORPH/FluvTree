"""How far the dynamic width's equilibrium sits from the closure's threshold width
when the narrowing coefficient takes its default, k_n = 8 Xi.

Balance of DESIGN-evolving-channel.md Sect. 6 at bankfull (h = H), gravel, bank at
its threshold so that Dq_s = q_s:
    W = 2 k_w (tau_beta - tau_c),   N = k_n q_s / (4 (1 - lambda_p) H) = 2 zeta_dot
    W = N  ->  (tau_beta - tau_c) / tau_c = zeta_dot / (k_w tau_c) = zeta_dot / U_w
First order: q_s is held at its threshold-channel value.
Inputs, all from the table in Sect. 8 of the design (gravel test river, continuous
bankfull flow): migration rate at Xi = 1, 6,735 m/yr; tau_c = 24.02 Pa; k_w for a
widening time of 1 yr (1.142e-7), and for noncohesive banks with k_E = 3.4e-3
(1.659e-6) and k_E = 1 (4.880e-4), in m/(Pa s). Xi: 1 (GRLP limit), and field
values 0.15 (Fraser 1943-71), 0.0545 (Fraser 1952-84), 0.0344 (Tanana, low).
"""
YR = 365.25 * 86400.0
zeta1, tau_c = 6735.0, 24.02
print("excess bank stress at the width equilibrium, as a fraction of threshold (zeta_dot / U_w)")
print(f"{'Xi':>8} {'zeta_dot [m/yr]':>16} | k_w=1.142e-7  k_w=1.659e-6  k_w=4.880e-4")
for Xi in (1.0, 0.15, 0.0545, 0.0344):
    z = Xi * zeta1
    row = [z / (kw * tau_c * YR) for kw in (1.142e-7, 1.659e-6, 4.880e-4)]
    print(f"{Xi:>8} {z:>16.1f} | " + "  ".join(f"{r:>11.4g}" for r in row))
print("U_w [m/yr]:", "  ".join(f"{kw * tau_c * YR:.4g}" for kw in (1.142e-7, 1.659e-6, 4.880e-4)))
