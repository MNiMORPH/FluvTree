"""
The streamwise length of the Froude fade: the distance over which a profile
crosses the band |1 - Fr^2| < delta.

Within the band the depth follows w(x) dh/ds = dS, with x = 1 - Fr^2,
Fr^2 = (h_c / h)^3, w the smoothed sensitivity (x + delta)^2 / (4 delta), and
dS the bed slope less the friction slope there (held fixed across the band).
So ds = w dh / dS, and for a small delta (dx = 3 dh / h_c):
  L_fade = (h_c / (3 dS)) * integral of w dx over the band = (2 / 9) delta^2 h_c / dS.
First table: that formula against the integral done numerically (h_c = 1,
dS = 0.01; trapezoid, 200,001 points).
Second table: grains alone, delta_g^2 = 9 (D / h)^3 (1 - 6 S) (the note's
constants, assumed), a channel at the threshold of motion (tau*_cr = 0.06,
R = 1.65), dS taken as the bed slope S:
  L_fade / D = 2 (D / h)^3 B_D (1 - 6 S),  B_D = h / (D S).
Run: python docs/analysis-froude-fade/fade_length.py
"""
import numpy as np

print(__doc__)


def w(x, d):
    return np.where(x >= d, x, np.where(x <= -d, 0.0, (x + d) ** 2 / (4 * d)))


dS = 0.01
print("delta   numerical [h_c]   (2/9) delta^2 h_c / dS")
for d in (0.05, 0.1, 0.3):
    hh = np.linspace((1 + d) ** (-1 / 3), (1 - d) ** (-1 / 3), 200001)
    f = w(1 - hh ** -3.0, d)
    L = np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(hh)) / dS
    print("%.2f    %.5f           %.5f" % (d, L, 2 / 9 * d * d / dS))
R, T = 1.65, 0.06
print("\nS       h/D    B_D     L_fade [D]  L_fade [h]  backwater length [D]  short cutoff 6 h [D]")
for S in (0.03, 0.01, 0.003):
    hD = R * T / S
    B = hD / S
    L = 2 * hD ** -3 * B * (1 - 6 * S)
    print("%.3f   %5.1f  %6.0f   %6.2f      %6.3f      %8.0f              %6.0f" % (S, hD, B, L, L / hD, B, 6 * hD))
