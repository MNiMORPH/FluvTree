"""Measured equilibrium slope against Qs,in/Qw, with GRLP's equilibrium line.

Points: phase-end means of the authors' slope over the last 60 min of each phase
(same windows as equilibria.py), plotted at Qs,in (bulk, incl. pores)/Qw.
Filled black: the 2.5 m wide flume of Tofelde et al. (2019). Open black: phases
still trending at their end (DQs, DQw; see equilibria.out section 2).
Gray squares: the separate fixed-width (1.905 cm) flume, SmallFlume_JuanLouis_1.ods.
Lines: GRLP S = (0.65 Qs,in / (k_Qs Qw))^(6/7) with k_Qs = 0.041 (black) and with
k_Qs multiplied by the geometric mean of 'mult' over the nine reference-condition
phases (gray; printed when run: 4.67; AW's 2019 script used 4.64).
Output: fig_slope_vs_QsQw.pdf/.png
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import equilibria as E
sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
from figstyle import use_style, along
try:
    from figcheck import check_figure
except ImportError:
    check_figure = None

use_style(fontsize=9)
d, W = E.load()
pts = []
for run, lab, t0, t1, Qw, Qs in E.PHASES:
    if lab == "high base level":
        continue
    S = E.window(d[run], t1 - 60, t1, 3).mean()
    pts.append((Qs / Qw, S, run, lab))
mult = [E.solid(Qs) / (E.k_Qs * Qw * E.mLs * S**(7/6)) for x, S, r, l in pts
        for (rr, ll, a, b, Qw, Qs) in E.PHASES if rr == r and ll == l and Qs == 1.29 and Qw == 94.6]
m = np.exp(np.mean(np.log(mult)))
print(f"k_Qs multiplier fitted to the reference phases (geometric mean, n = {len(mult)}): {m:.2f}")

fig, ax = plt.subplots(figsize=(5.0, 3.6), layout="constrained")
x = np.logspace(np.log10(1.5e-3), np.log10(0.3), 200)
S_g = (0.65 * x / E.k_Qs)**(6/7)
S_m = (0.65 * x / (m * E.k_Qs))**(6/7)
YL = (0.03, 0.4)
kg = (S_g >= YL[0]) & (S_g <= YL[1]); km = (S_m >= YL[0]) & (S_m <= YL[1])
ax.loglog(x[kg], S_g[kg], color="k", lw=2.5)
ax.loglog(x[km], S_m[km], color="0.6", lw=2.5)
trend = {("DQs", "Qs,in /5.9"), ("DQw_IQw", "Qw /2")}
for xx, S, r, l in pts:
    ax.plot(xx, S, "o", ms=6, mec="k", mfc="white" if (r, l) in trend else "k", mew=1.5)
sf = np.array([(2.31, 0.1778), (1.82, 0.1662), (1.33, 0.1453), (0.85, 0.1116), (0.20, 0.0552), (0.53, 0.0761)])
ax.plot(sf[:, 0] / 12.02, sf[:, 1], "s", ms=6, mfc="0.6", mec="0.6")
ax.set_xlim(1.5e-3, 0.3); ax.set_ylim(*YL)
from matplotlib.ticker import FixedLocator, NullFormatter, FixedFormatter
ax.yaxis.set_major_locator(FixedLocator([0.03, 0.05, 0.1, 0.2, 0.4])); ax.yaxis.set_major_formatter(FixedFormatter(["0.03", "0.05", "0.1", "0.2", "0.4"])); ax.yaxis.set_minor_formatter(NullFormatter())
ax.xaxis.set_major_locator(FixedLocator([0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2])); ax.xaxis.set_major_formatter(FixedFormatter(["0.002", "0.005", "0.01", "0.02", "0.05", "0.1", "0.2"])); ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xlabel(r"$Q_{s,in}/Q_w$ [-]", fontweight="bold")
ax.set_ylabel("Slope [-]", fontweight="bold")
along(ax, x[kg], S_g[kg], 4.0e-3, "GRLP", side=+1, gap=8, span=1e-3)
along(ax, x[km], S_m[km], 1.0e-1, r"GRLP, $k_{Qs} \times$" + f"{m:.1f}", side=-1, gap=16, span=1e-2, color="0.45")
kw = dict(fontsize=8, fontweight="bold")
ax.text(0.03, 0.040, "2.5 m flume\n(Tofelde et al. 2019)", ha="center", va="center", **kw)
ax.annotate(r"$Q_w\times2$", (1.29 / 189.2, 0.0436), xytext=(-9, -3), textcoords="offset points", ha="right", va="center", **kw)
ax.annotate(r"$Q_{s,in}/5.9$", (0.22 / 94.6, 0.0615), xytext=(8, -9), textcoords="offset points", ha="left", va="center", **kw)
ax.annotate(r"$Q_{s,in}\times2$", (2.6 / 94.6, 0.0772), xytext=(10, -11), textcoords="offset points", ha="left", va="center", **kw)
ax.annotate(r"$Q_w/2$", (1.29 / 47.2, 0.0833), xytext=(9, 7), textcoords="offset points", ha="left", va="center", **kw)
ax.text(0.09, 0.205, "1.9 cm fixed-\nwidth flume", ha="center", va="center", color="0.45", **kw)
if check_figure:
    probs = check_figure(fig, pad_px=3)
    print("figcheck:", "clean" if not probs else probs)
fig.savefig(os.path.join(HERE, "fig_slope_vs_QsQw.pdf"))
fig.savefig(os.path.join(HERE, "fig_slope_vs_QsQw.png"), dpi=200)
