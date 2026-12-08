"""
The grains' part of the width of the Froude fade against the relative
submergence h / D, the group on which it collapses
(docs/note-froude-fade/froude-fade.tex, Equation for delta_g):
  delta_g = 6 sqrt(3) c_sigma sqrt(c_l / c_s) (D / h)^(3/2) sqrt(1 - c_s S),
  c_sigma = 0.5, c_l = 2, c_s = 6 (assumed, not measured).
Lines: channels at 1, 2 and 4 times the Shields stress of incipient motion
(tau*_cr = 0.06, R = 1.65; S = R tau* / (h / D)), the same three as in
grain_kernel.png, where they lie apart against B_D = h / (D S). Here they
differ only by sqrt(1 - c_s S). Dashed: the limit of a gentle slope,
3.0 (D / h)^(3/2). The upper axis is tau* B_D = (h / D)^2 / R.
Run: python docs/analysis-froude-fade/collapse.py   (writes grain_collapse.png)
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
print(__doc__)
use_style(fontsize=9)
fig, a = plt.subplots(figsize=(4.6, 3.8), constrained_layout=True)
hD = np.logspace(0.3, 2, 300)
lead = 6.0 * np.sqrt(3.0) * C_SIGMA * np.sqrt(C_L / C_S) * hD ** -1.5
a.set_xscale("log"); a.set_yscale("log")
a.set_xlim(hD[0], hD[-1]); a.set_ylim(0.002, 2.0)
a.plot(hD, lead, color="0.5", lw=1.2, ls=(0, (4, 3)))
for stage, color, lw in ((4.0, "0.65", 5.0), (2.0, "0.4", 3.5), (1.0, "k", 2.0)):
    S = R * TAU_CR * stage / hD
    d = lead * np.sqrt(np.maximum(1.0 - C_S * S, 0.0))
    a.plot(hD, np.where(d > 0, d, np.nan), color=color, lw=lw)
    k = np.argmin(np.abs(hD - 10.0))
    print("stage %g: at h/D = 10, S %.4f, delta_g %.4f (gentle-slope limit %.4f)" % (stage, S[k], d[k], lead[k]))
along(a, hD, lead, 14.0, "one, two and four times\nthe threshold stress", side=+1, gap=20, span=8.0, fontsize=9)
top = a.secondary_xaxis("top", functions=(lambda v: v ** 2 / R, lambda v: np.sqrt(R * np.maximum(v, 1e-12))))
top.set_xlabel(r"$\tau^* B_D = (h/D)^2 / R$", fontweight="bold")
a.set_xlabel(r"Relative submergence, $h / D$", fontweight="bold")
a.set_ylabel(r"Width of the fade from grains, $\delta_g$", fontweight="bold")
if check_figure is not None:
    print("figure check: %d problem(s)" % len(check_figure(fig, pad_px=3)))
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "grain_collapse.png"), dpi=200)
