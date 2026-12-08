"""
The grain relief that the flow feels, in grain diameters, against the
relative submergence h / D (docs/note-froude-fade/froude-fade.tex).
  zeta_rms / D = 2 c_sigma sqrt(c_l / c_s) (D / h)^(1/2) sqrt(1 - c_s S)
               = delta_g (h / D) / (3 sqrt(3)),
the standard deviation of the bed relief between the short cutoff c_s h and
the backwater length, over the grain size; c_sigma = 0.5, c_l = 2, c_s = 6
(assumed, not measured). delta_g itself has no dimension, so it is its length,
zeta_rms, that is put over D here. Lines: channels at 1, 2 and 4 times the
Shields stress of incipient motion (tau*_cr = 0.06, R = 1.65). Dashed: the
limit of a gentle slope, 0.577 (D / h)^(1/2).
Run: python docs/analysis-froude-fade/relief.py   (writes grain_relief.png)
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
fig, a = plt.subplots(figsize=(4.6, 3.6), constrained_layout=True)
hD = np.logspace(0.3, 2, 300)
lead = 2.0 * C_SIGMA * np.sqrt(C_L / C_S) * hD ** -0.5
a.set_xscale("log")
a.set_xlim(hD[0], hD[-1]); a.set_ylim(0.0, 0.45)
a.plot(hD, lead, color="0.5", lw=1.2, ls=(0, (4, 3)))
for stage, color, lw in ((4.0, "0.65", 5.0), (2.0, "0.4", 3.5), (1.0, "k", 2.0)):
    S = R * TAU_CR * stage / hD
    z = lead * np.sqrt(np.maximum(1.0 - C_S * S, 0.0))
    a.plot(hD, np.where(z > 0, z, np.nan), color=color, lw=lw)
    for v in (3.0, 10.0, 30.0):
        k = np.argmin(np.abs(hD - v))
        print("stage %g, h/D %g: zeta_rms/D %.4f" % (stage, v, z[k]))
along(a, hD, lead, 22.0, "one, two and four times\nthe threshold stress", side=+1, gap=18, span=10.0, fontsize=9)
a.set_xlabel(r"Relative submergence, $h / D$", fontweight="bold")
a.set_ylabel(r"Grain relief felt by the flow, $\zeta_\mathrm{rms} / D$", fontweight="bold")
if check_figure is not None:
    print("figure check: %d problem(s)" % len(check_figure(fig, pad_px=3)))
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "grain_relief.png"), dpi=200)
