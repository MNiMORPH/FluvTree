"""
WITHDRAWN 2026-12-05: the term "the flow's own length" (delta_h) is not a spread of
Froude numbers and was taken out of the transfer function (AW: the flow alone should
give an approximately instantaneous jump). Kept as a record; it no longer writes into
the note.

A transfer function from the grains and the flow to the width delta of the
Froude fade (docs/note-froude-fade/froude-fade.tex, section "A transfer
function"):

  delta^2 = delta_g^2 + delta_h^2,
  delta_g^2 = A (D / h)^3 (1 - c_s S),  A = 108 c_sigma^2 c_l / c_s = 9
      grains: the spread of local 1 - Fr^2 from bed relief between the
      short cutoff c_s h and the backwater length;
  delta_h^2 = (9 / 2) c_h S
      the flow itself: a profile cannot cross critical flow in less than
      c_h depths (its pressure is not hydrostatic there), and the fade
      length (2 / 9) delta^2 h / S is that long at this delta.
Constants (assumed, not measured): c_sigma = 0.5, c_l = 2, c_s = 6, c_h = 4.
With these the fade length is L_fade = c_h h + 2 (D / h)^3 (1 - c_s S) h / S.
In AW's number B_D = h / (D S): delta^2 = A (D/h)^3 + (9/2) c_h (h/D) / B_D
(less the small term A c_s S (D/h)^3).

Left: delta and its two parts against slope for a gravel channel at the
threshold of motion (h / D = R tau*_cr / S, tau*_cr = 0.06, R = 1.65).
Right: delta against the relative submergence h / D at three slopes.
Run: python docs/analysis-froude-fade/transfer.py
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
from figstyle import use_style, along
try:
    from figcheck import check_figure
except ImportError:
    check_figure = None

C_SIGMA, C_L, C_S, C_H = 0.5, 2.0, 6.0, 4.0
A = 108.0 * C_SIGMA ** 2 * C_L / C_S
R, TAU_CR = 1.65, 0.06


def parts(hD, S):
    g2 = A * hD ** -3.0 * np.maximum(1.0 - C_S * S, 0.0)
    h2 = 4.5 * C_H * S * np.ones_like(hD)
    return np.sqrt(g2), np.sqrt(h2), np.sqrt(g2 + h2)


print(__doc__)
print("threshold of motion: S, h/D, B_D, delta_g, delta_h, delta, L_fade [h]")
for S in (0.1, 0.05, 0.03, 0.02, 0.01, 0.003, 0.001):
    hD = np.array([R * TAU_CR / S])
    g, h, d = parts(hD, S)
    print("  %.3f  %6.2f  %7.0f   %.3f   %.3f   %.3f   %.2f"
          % (S, hD[0], hD[0] / S, g[0], h[0], d[0], 2.0 / 9.0 * d[0] ** 2 / S))
S_x = np.sqrt(4.5 * C_H * (R * TAU_CR) ** 3 / A)
print("the two parts are equal at S = %.4f (h/D = %.2f), neglecting 1 - c_s S" % (S_x, R * TAU_CR / S_x))

use_style(fontsize=9)
fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.5), constrained_layout=True)
S = np.logspace(-3, -1, 300)
g, h, d = parts(R * TAU_CR / S, S)
a.set_xscale("log"); a.set_yscale("log")
a.set_xlim(S[0], S[-1]); a.set_ylim(0.005, 3.0)
a.plot(S, g, color="0.6", lw=2.0, gid="clip-ok")       # leaves the frame at the bottom: grains at gentle slopes
a.plot(S, h, color="0.6", lw=2.0, ls=(0, (4, 3)))
a.plot(S, d, color="k", lw=3.0)
along(a, S, g, 4.5e-3, "grains", side=-1, gap=9, span=3e-3, color="0.35", fontsize=9)
along(a, S, h, 6.0e-3, "the flow's own length", side=-1, gap=10, span=5e-3, color="0.35", fontsize=9)
along(a, S, d, 4.5e-2, "together", side=+1, gap=9, span=3e-2, fontsize=9)
a.set_xlabel("Slope, at the threshold of motion", fontweight="bold")
a.set_ylabel(r"Width of the fade, $\delta$", fontweight="bold")

hD = np.logspace(0.3, 2, 300)
b.set_xscale("log"); b.set_yscale("log")
b.set_xlim(hD[0], hD[-1]); b.set_ylim(0.005, 3.0)
for S0, color, lw, x0 in ((0.001, "0.65", 2.0, 40.0), (0.01, "0.4", 2.0, 40.0), (0.03, "k", 3.0, 40.0)):
    d0 = parts(hD, S0)[2]
    b.plot(hD, d0, color=color, lw=lw)
    along(b, hD, d0, x0, "S = %g" % S0, side=+1, gap=7, span=30.0, color="k" if S0 > 0.02 else "0.35", fontsize=9)
b.plot(hD, parts(hD, 0.0)[0], color="0.6", lw=1.2, ls=(0, (1, 2)), gid="clip-ok")   # grains alone; leaves the frame
along(b, hD, parts(hD, 0.0)[0], 4.2, "grains alone", side=-1, gap=9, span=3.0, color="0.35", fontsize=9)
b.set_xlabel(r"Relative submergence, $h / D$", fontweight="bold")
b.set_ylabel(r"Width of the fade, $\delta$", fontweight="bold")

if check_figure is not None:
    print("figure check: %d problem(s)" % len(check_figure(fig, pad_px=3)))
here = os.path.dirname(os.path.abspath(__file__))

fig.savefig(os.path.join(here, "transfer_withdrawn.png"), dpi=200)
