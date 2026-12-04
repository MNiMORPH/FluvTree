"""
How a water level offered from below is felt by the section at the lower end
of a reach, as a function of that section's Froude number at the level
(derivation given to AW on 2026-12-05; rectangular section, unit discharge q).

  E(h) = h + q^2 / (2 g h^2),  dE/dh = 1 - Fr^2,  Fr^2 = (h_c / h)^3,
  E_felt(h_L) = E(h_L) for h_L >= h_c, E(h_c) = 3 h_c / 2 below it,
  so dE_felt/dh_L = max(1 - Fr^2, 0);
  smoothed over the band |1 - Fr^2| < delta, and exact outside it:
  dE_felt/dh_L = w = x for x >= delta, (x + delta)^2 / (4 delta) inside the
  band, 0 for x <= -delta, with x = 1 - Fr^2;
  E_felt integrated from a depth of 6 h_c downwards (trapezoid, 20,001 points).
  (A first form, w = [x + sqrt(x^2 + delta^2)] / 2, was dropped: it leaves the
  sensitivity above 1 at low Froude number and shifts the energy at every depth.)

Left: the energy felt against the depth offered, both over h_c. Right: the
sensitivity dE_felt/dh_L against the Froude number at the offered level.
delta = 0 is the ideal rule; 0.1 and 0.3 are for illustration (not chosen).
Run: python docs/analysis-froude-fade/fade.py   (writes fade.png beside it)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
from figstyle import use_style, along, frame_to
try:
    from figcheck import check_figure
except ImportError:
    check_figure = None

use_style(fontsize=9)
h = np.linspace(6.0, 0.35, 20001)                  # h_L / h_c, from deep to shallow
F2 = h ** -3.0                                     # Fr^2 at the offered level
E = h + 0.5 / h ** 2                               # E / h_c


def weight(delta):
    x = 1.0 - F2
    if delta == 0:
        return np.maximum(x, 0.0)
    return np.where(x >= delta, x, np.where(x <= -delta, 0.0, (x + delta) ** 2 / (4.0 * delta)))


def felt(delta):
    w = weight(delta)
    return E[0] + np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(h))])


fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.4), constrained_layout=True)
view = (h >= 0.45) & (h <= 2.0)
x = h[view][::-1]
curves = {d: felt(d)[view][::-1] for d in (0.0, 0.3)}
raw = E[view][::-1]
frame_to(a, [x], [[1.3, 2.3]], pad=(0.0, 0.0, 0.0, 0.0))
a.plot(x, raw, color="0.6", lw=1.5, ls=(0, (4, 3)), gid="clip-ok")   # leaves the frame at the top: the branch that is not felt
a.plot(x, curves[0.3], color="0.6", lw=2.0)
a.plot(x, curves[0.0], color="k", lw=3.0)
a.plot([1.0], [1.5], "o", color="k", ms=6)
along(a, x, raw, 0.57, "not felt", side=+1, gap=7, color="0.4", fontsize=9)
along(a, x, curves[0.0], 1.6, "felt: the subcritical branch", side=-1, gap=9, fontsize=9)
along(a, x, curves[0.0], 0.66, "critical\ncontrol", side=-1, gap=16, fontsize=9)
a.annotate("Fr = 1", (1.0, 1.5), (0, -9), textcoords="offset points", ha="center", va="top", fontsize=9)
a.set_xlabel(r"Depth offered from below, $h_L / h_c$", fontweight="bold")
a.set_ylabel(r"Energy head felt, $E_\mathrm{felt} / h_c$", fontweight="bold")

Fr = np.sqrt(F2)
keep = Fr <= 2.0
Fr = Fr[keep]
frame_to(b, [Fr, [0.0]], [[0.0, 1.0]], pad=(0.0, 0.0, 0.03, 0.04))
for d, color, lw in ((0.3, "0.6", 2.0), (0.1, "0.35", 2.0), (0.0, "k", 3.0)):
    b.plot(Fr, weight(d)[keep], color=color, lw=lw)
along(b, Fr, weight(0.0)[keep], 0.55, r"$1 - \mathrm{Fr}^2$", side=-1, gap=10, fontsize=9)
along(b, Fr, weight(0.0)[keep], 1.6, "not felt", side=+1, gap=7, fontsize=9)
for d, off, color in ((0.3, (38, 38), "0.4"), (0.1, (30, 16), "0.25")):
    b.annotate(r"smoothed, $\delta = %g$" % d, (1.0, d / 4.0), off, textcoords="offset points",
               ha="left", va="bottom", fontsize=9, color=color,
               arrowprops=dict(arrowstyle="-", color=color, lw=0.8, shrinkA=1, shrinkB=3))
b.set_xlabel(r"Froude number at the offered level, Fr", fontweight="bold")
b.set_ylabel(r"Sensitivity, $\mathrm{d}E_\mathrm{felt} / \mathrm{d}h_L$", fontweight="bold")

if check_figure is not None:
    problems = check_figure(fig, pad_px=3)
    print("figure check: %d problem(s)" % len(problems))
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fade.png"), dpi=200)
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "note-froude-fade", "fade.pdf"))
