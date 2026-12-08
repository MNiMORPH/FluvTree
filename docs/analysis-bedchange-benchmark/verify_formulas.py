"""Are FluvTree's and D-Flow FM's Engelund-Hansen the same formula, with the
coefficients chosen for the benchmark?  Both are evaluated at the same flow
(discharge Q, width b, slope S; the depth from Manning with the hydraulic radius
R_h = b h / (b + 2 h)) and their unit loads q_s [m2/s, solid volume] printed.

FluvTree: SandClosure._unit_sediment_discharge(R_h, S), called as the solver calls it
  (closure built with hydraulic_radius=True), and sediment_discharge_fixed_width / b.
D-Flow FM: tranb1.f90 (Delft3D morphology library, commit 5102fa8e) transcribed:
  th   = (u / C)**2 / (delta * d50)
  q_s  = 0.05 * ACal * (C**2 / g) * d50**1.5 * sqrt(g * delta) * th**2.5   (SusFac = 0)
  with C = R_h**(1/6) / n (get_chezy.f90, Manning), u = Q / (b h), delta = (rhosol -
  rhow) / rhow, and ACal = 1.
Run: PYTHONPATH=../../src python verify_formulas.py"""
import numpy as np
from fluvtree.closures.sand import SandClosure

print(__doc__)
c = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True)
Q, b = 12000.0, 2419.839098914469
ACAL, RHOSOL, RHOW, G = 1.0, 2650.0, 1000.0, 9.805
print(f"closure: D = {c.D} m, n = {c.n}, rho_s = {c.rho_s}, rho = {c.rho}, g = {c.g}, "
      f"lambda_p = {c.lambda_p}, hydraulic_radius = {c.hydraulic_radius}")
print(f"D-Flow FM side: ACal = {ACAL}, RhoSol = {RHOSOL}, Rhomean = {RHOW}, Ag = {G}")
print(f"{'S':>10} {'h [m]':>10} {'R_h [m]':>10} {'u [m/s]':>9} {'q_s FluvTree':>15} "
      f"{'q_s FluvTree Qs/b':>18} {'q_s Delft':>15} {'rel. diff':>10}")
for S in (5e-5, 1.0e-4, 1.5e-4, 3.0e-4, 6.0e-4):
    h = float(c.flow_depth_fixed_width(Q, S, b))
    R = b * h / (b + 2 * h)
    qs_ft = float(c._unit_sediment_discharge(R, S))
    qs_ft2 = float(c.sediment_discharge_fixed_width(Q, S, b)) / b
    C = R ** (1 / 6.0) / c.n
    u = Q / (b * h)
    delta = (RHOSOL - RHOW) / RHOW
    th = (u / C) ** 2 / (delta * c.D)
    qs_d = 0.05 * ACAL * (C ** 2 / G) * c.D ** 1.5 * np.sqrt(G * delta) * th ** 2.5
    print(f"{S:10.2e} {h:10.5f} {R:10.5f} {u:9.5f} {qs_ft:15.9e} {qs_ft2:18.9e} {qs_d:15.9e} "
          f"{(qs_d - qs_ft) / qs_ft:10.2e}")
