"""
Scales of bed relief and the width delta of the Froude fade
(docs/note-froude-fade/froude-fade.tex; figures written there).

grain_kernel, left: the grains' part of delta against the grain backwater number
B_D = h / (D S), for a channel at 1, 2 and 4 times the Shields stress of
incipient motion.
  delta_g = 6 sqrt(3) c_sigma (D / h)^(3/2) sqrt(c_l (1 / c_s - S)),
  i.e. delta_g^2 = 108 c_sigma^2 c_l (D / h)^2 [D / (c_s h) - 1 / B_D],
  with the bed's scatter sigma_z = c_sigma D, its correlation length c_l D,
  and the free surface following relief longer than c_s h:
  c_sigma = 0.5, c_l = 2, c_s = 6 (assumed here, not measured).
  At a Shields stress tau*: h / D = R tau* / S (Grant, 1997, Eq. 5, with
  R = 1.65 and tau*_cr = 0.06), so h / D = sqrt(R tau* B_D), S = sqrt(R tau* / B_D).
grain_kernel, right: the grains' kernel K_g = delta_g^2 / delta_g^2(S -> 0)
= 1 - c_s S = 1 - c_s (h / D) / B_D: the share of the grains' relief that lies
between the short cutoff c_s h and the backwater length, against B_D, for
h / D of 3, 10 and 30; dots: each depth at the threshold of motion.
scales: the share of a relief of wavelength lambda that lies within one
backwater length, against the backwater number B = h / (S lambda) of Shaw and
McElroy (2016), as K = B^2 / (1 + B^2) (a shape assumed here), with the
ranges of B that their 2014 abstract reports for avulsions (about 1),
meanders (13 to 18), braid bars (13 to 37) and dunes (above 140), as read by
an agent and not by me, and the range of B_D for gravel at the threshold of
motion on slopes from 0.03 to 0.003.
Run: python docs/analysis-froude-fade/kernels.py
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

C_SIGMA, C_L, C_S = 0.5, 2.0, 6.0
R, TAU_CR = 1.65, 0.06


def delta_grains(B, stage):
    theta = R * TAU_CR * stage
    hD, S = np.sqrt(theta * B), np.sqrt(theta / B)
    return 6.0 * np.sqrt(3.0) * C_SIGMA * hD ** -1.5 * np.sqrt(C_L * np.maximum(1.0 / C_S - S, 0.0))


print(__doc__)
print("delta_g at the threshold of motion (tau* = %.2f):" % TAU_CR)
for S in (0.03, 0.02, 0.01, 0.005, 0.003):
    B = R * TAU_CR / S ** 2
    print("  S %.3f: h/D %.2f, B_D %.0f, delta_g %.4f" % (S, R * TAU_CR / S, B, delta_grains(B, 1.0)))

use_style(fontsize=9)
fig, (a, k) = plt.subplots(1, 2, figsize=(7.6, 3.7), constrained_layout=True)
fig2, b = plt.subplots(figsize=(4.4, 3.3), constrained_layout=True)
B = np.logspace(1.5, 5, 400)
a.set_xscale("log"); a.set_yscale("log")
a.set_xlim(B[0], B[-1]); a.set_ylim(0.003, 3.0)
for stage, color, lw in ((4.0, "0.65", 2.0), (2.0, "0.4", 2.0), (1.0, "k", 3.0)):
    a.plot(B, delta_grains(B, stage), color=color, lw=lw, gid="clip-ok")   # leaves the frame where delta_g > 3
lx = np.log10(B)
along(a, B, delta_grains(B, 1.0), 2.0e3, "threshold of motion", side=+1, gap=11, span=2.0e3, fontsize=9)
# the two gray lines lie too close for a label between them: named below, with leaders
for stage, name, xy, color in ((2.0, "twice its stress", (60.0, 0.022), "0.3"),
                               (4.0, "four times", (3.5e2, 0.0055), "0.5")):
    x0 = 4.0e2 if stage == 2.0 else 9.0e2
    a.annotate(name, (x0, delta_grains(x0, stage)), xy, ha="left", va="center", fontsize=9, color=color,
               arrowprops=dict(arrowstyle="-", color=color, lw=0.8, shrinkA=2, shrinkB=3))
top = a.secondary_xaxis("top", functions=(lambda v: np.sqrt(R * TAU_CR / v), lambda s: R * TAU_CR / s ** 2))
top.set_xticks([0.03, 0.01, 0.003, 0.001])
top.set_xticklabels(["0.03", "0.01", "0.003", "0.001"])
top.set_xlabel("Slope at the threshold of motion", fontweight="bold")
a.set_xlabel(r"Grain backwater number, $B_D = h / (D\,S)$", fontweight="bold")
a.set_ylabel(r"Width of the fade from grains, $\delta_g$", fontweight="bold")

# the grains' kernel: the share of their relief that lies in the band, against B_D
Bk = np.logspace(0.5, 5, 600)
k.set_xscale("log")
k.set_xlim(Bk[0], Bk[-1]); k.set_ylim(0.0, 1.08)
for hD, color, lw in ((30.0, "0.65", 2.0), (10.0, "0.4", 2.0), (3.0, "k", 3.0)):
    Kg = np.maximum(1.0 - C_S * hD / Bk, 0.0)
    k.plot(Bk, Kg, color=color, lw=lw)
    Bt = hD ** 2 / (R * TAU_CR)                  # this depth at the threshold of motion
    k.plot([Bt], [1.0 - C_S * hD / Bt], "o", color=color, ms=6, mec="k", mew=0.8)
    x0 = {3.0: 45.0, 10.0: 1.6e2, 30.0: 5.0e2}[hD]
    along(k, Bk, Kg, x0, r"$h/D = %g$" % hD, side=-1, gap=9, span=0.5 * x0, color=color if hD < 5 else "0.3",
          fontsize=9)
k.set_xlabel(r"Grain backwater number, $B_D = h / (D\,S)$", fontweight="bold")
k.set_ylabel(r"Grains' kernel, $K_g = 1 - c_s S$", fontweight="bold")

Bw = np.logspace(-1, 5, 400)
b.set_xscale("log")
b.set_xlim(Bw[0], Bw[-1]); b.set_ylim(0.0, 1.08)
b.plot(Bw, Bw ** 2 / (1.0 + Bw ** 2), color="k", lw=3.0)
ranges = (("avulsions", 0.7, 1.4, 0.14), ("meanders", 13.0, 18.0, 0.30), ("braid bars", 13.0, 37.0, 0.46),
          ("dunes", 140.0, 2.0e3, 0.62), ("gravel", R * TAU_CR / 0.03 ** 2, R * TAU_CR / 0.003 ** 2, 0.78))
for name, lo, hi, y in ranges:
    b.plot([lo, hi], [y, y], color="0.55", lw=5.0, solid_capstyle="butt")
    left = name == "dunes"
    b.annotate(name, (lo if left else hi, y), (-5 if left else 5, 0), textcoords="offset points",
               ha="right" if left else "left", va="center", fontsize=9)
b.annotate("", (6.0e3, 0.62), (2.0e3, 0.62), arrowprops=dict(arrowstyle="->", color="0.55", lw=1.5))
b.set_xlabel(r"Backwater number of the relief, $B_\lambda = h / (S\,\lambda)$", fontweight="bold")
b.set_ylabel(r"Weight of the relief, $K_\mathrm{long}$", fontweight="bold")

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "note-froude-fade")
for f, name in ((fig, "grain_kernel"), (fig2, "scales")):
    if check_figure is not None:
        print("figure check, %s: %d problem(s)" % (name, len(check_figure(f, pad_px=3))))
    f.savefig(os.path.join(out, name + ".pdf"))
    f.savefig(os.path.join(here, name + ".png"), dpi=200)
