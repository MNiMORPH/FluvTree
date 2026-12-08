"""Field scale of the bar-field experiment, and the threshold thread (Parker / Wickert and Schildgen 2019).

Run: /home/awickert/anaconda3/bin/python scale.py > scale.out

PROPOSALS (each chosen here, none given by AW):
  valley slope S = 0.005; D50 = D = 0.045 m (gravel); R = 1.65; rho = 1000 kg/m3; g = 9.81 m/s2.
  critical Shields stress theta_c = 0.0495 (Wong and Parker 2006, as in GRLP and the laboratory agent's analyze.py).
  threshold thread: bed Shields stress (1 + eps) theta_c with 1 + eps = 1.2 (Parker 1978; Wickert and Schildgen 2019),
    wide-channel depth-slope product: h_t = 1.2 theta_c R D / S.
  friction: Manning-Strickler, u = 8.1 (h / k_s)^(1/6) sqrt(g h S), k_s = 6.8 D; identical to Manning with
    n = k_s^(1/6) / (8.1 sqrt(g)) at every depth (the laboratory agent's run_anuga.py states the same identity).
  thread discharge Q_t = 100 m3/s (tens of meters wide, about 1 m deep): b_t = Q_t / (h_t u_t).
Bed load, Wong and Parker 2006: q = 3.97 sqrt(R g D^3) (theta - theta_c)^1.5 [m2/s of solids].
"""
import numpy as np

S, D, R, g = 0.005, 0.045, 1.65, 9.81
TH_C = 0.0495
ks = 6.8 * D
n = ks ** (1 / 6) / (8.1 * np.sqrt(g))
Qt = 100.0
print(__doc__)
th_t = 1.2 * TH_C
h_t = th_t * R * D / S
u_t = 8.1 * (h_t / ks) ** (1 / 6) * np.sqrt(g * h_t * S)
b_t = Qt / (h_t * u_t)
q_t = 3.97 * np.sqrt(R * g * D ** 3) * (th_t - TH_C) ** 1.5
print("k_s = %.4f m; Manning n = %.4f s m^-1/3" % (ks, n))
print("THRESHOLD THREAD: theta = %.4f (1.2 theta_c); depth h_t = %.3f m (= %.1f D); velocity %.3f m/s; "
      "unit discharge %.3f m2/s; Froude %.3f" % (th_t, h_t, h_t / D, u_t, h_t * u_t, u_t / np.sqrt(g * h_t)))
print("  for Q_t = %.0f m3/s: width b_t = %.1f m; b_t / h_t = %.1f; bed load per unit width %.3g m2/s, thread load %.3g m3/s"
      % (Qt, b_t, b_t / h_t, q_t, q_t * b_t))
print("  Wickert and Schildgen 2019 form b = k_b Q S^(7/6) / D^(3/2): implied k_b = %.3f" % (b_t * D ** 1.5 / (Qt * S ** (7 / 6))))
print("  tau / (rho g h S) = 1 by construction (wide channel).")
for h in (0.25, 0.5, 0.88, 1.5, 2.0):
    u = 8.1 * (h / ks) ** (1 / 6) * np.sqrt(g * h * S)
    th = h * S / (R * D)
    print("  plane-bed depth %.2f m: u %.2f m/s, q_w %.2f m2/s, Froude %.2f, theta/theta_c %.2f" % (h, u, h * u, u / np.sqrt(g * h), th / TH_C))
