"""The two fitted lengths on the light Beaver Y's creek section (node 7; its Q, b, bank height H, valley B),
as the water rises from in bank to 1 m over the banks: X/h of "exact" and of "section", the decay length
lambda = X / (kappa S) with kappa = 10/3 and S = (Q/K)^2, and the fitted weight psi(L/lambda) on a 100-m cell."""
import os, sys, warnings
import numpy as np
R = os.path.expanduser("~/models/FluvTree-backwater")
sys.path.insert(0, os.path.join(R, "src")); sys.path.insert(0, os.path.join(R, "docs", "analysis-two-flow"))
import beaver_y as BY
net, s = BY.build("divided")
j = 7
H, b, Q, B = (s.z_f - s.z_t)[j], s.b[j], s._Qn[j], s._Bn[j]
L = 100.0
print("node %d: H %.3f m, b %.1f m, B %.0f m, Q %.2f m3/s, cell %.0f m" % (j, H, b, B, Q, L))
print("%8s %9s %9s %10s %10s %7s %7s" % ("y [m]", "X/h ex", "X/h sec", "lam ex", "lam sec", "psi ex", "psi sec"))
psi = lambda r: 1.0 / (1.0 - np.exp(-r)) - 1.0 / r if r > 1e-8 else 0.5
for y in (-0.2, -0.05, 0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
    h = np.array([H + y])
    a = (np.array([H]), np.array([b]), np.array([Q]), np.array([B]))
    s._fit_length = "exact"; fe = s._fit_ratio(h, *a)[0][0]
    s._fit_length = "section"; fs = s._fit_ratio_section(h, *a)[0]
    g = s._geometry_two(h, a[0], a[1], a[3]); K = (g["K_c"] + g["K_f"])[0]; S = (Q / K) ** 2
    lam_e, lam_s = fe * h[0] / (10 / 3 * S), fs * h[0] / (10 / 3 * S)
    print("%8.3f %9.4f %9.4f %10.1f %10.1f %7.3f %7.3f" % (y, fe, fs, lam_e, lam_s,
          psi(L / lam_e) if lam_e > 0 else 1.0, psi(L / lam_s) if lam_s > 0 else 1.0))
