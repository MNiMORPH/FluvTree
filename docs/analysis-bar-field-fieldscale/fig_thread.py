"""Single sinuous thread, width sweep at Q = 100 m3/s: margin terms over load at the margin lines against the
thread's design width (at half depth) over the threshold thread's width b_t = 56.4 m (scale.out).
Black: net F/q; gray: gravity G/q; light gray: advection A/q; dashed gray: diffusion D/q.
Left: G = r / sqrt(theta); right: G = 0.25. l_d = lambda G. Margin frame, threshold-bounded margins.
Run after analyze_field.py on runs/th_b*_Q100.npz: /home/awickert/anaconda3/bin/python -I fig_thread.py
"""
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
try:
    from figstyle import use_style
    from figcheck import check_figure
except ImportError:
    use_style = lambda: None
    check_figure = None
use_style()
B_T = 56.4
S = []
for f in glob.glob("derived/th_b*_Q100_summary.json"):
    s = json.load(open(f))
    s["b_design"] = float(s["tag"].split("_b")[1].split("_")[0])
    S.append(s)
S.sort(key=lambda s: s["b_design"])
x = np.array([s["b_design"] for s in S]) / B_T
fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.4), constrained_layout=True)
for ax, case, title in ((axs[0], "Gr_ld", "r"), (axs[1], "G0.25_ld", "0.25")):
    M = [s["margin_" + case] for s in S]
    F, G, A, Dd = (np.array([m[k] for m in M]) for k in ("F_q", "G_q", "A_q", "D_q"))
    ax.axhline(0, color="0.75", lw=0.8)
    ax.plot(x, F, "-o", color="k", lw=2.5, ms=4)
    ax.plot(x, G, "-o", color="0.5", lw=2.5, ms=4)
    ax.plot(x, A, "-", color="0.75", lw=2.0)
    ax.plot(x, Dd, "--", color="0.5", lw=2.0)
    ax.set_xlabel("Thread width / threshold width [-]", fontweight="bold")
    ax.set_xlim(0.3, 2.3)
    lo, hi = min(F.min(), G.min(), A.min(), Dd.min()), max(F.max(), G.max(), A.max(), Dd.max())
    ax.set_ylim(lo - 0.25 * (hi - lo), hi + 0.25 * (hi - lo))
    # label positions in data units, chosen per panel by eye and checked with figcheck
    pos = {"r": dict(net=(1.22, 0.026, "top"), gravity=(0.78, 0.075, "bottom"), advection=(2.0, 0.012, "top"), diffusion=(1.0, -0.010, "top")),
           "0.25": dict(net=(0.5, 0.0145, "bottom"), gravity=(1.05, 0.0088, "bottom"), advection=(1.42, 0.0375, "bottom"), diffusion=(1.0, -0.0016, "top"))}[title]
    for name, col in (("net", "k"), ("gravity", "0.45"), ("advection", "0.6"), ("diffusion", "0.45")):
        px, py, va = pos[name]
        ax.text(px, py, name, fontweight="bold", color=col, va=va, ha="left")
    ax.text(2.25, 0.97 * ax.get_ylim()[1], "G = %s" % ("r / sqrt(theta)" if title == "r" else "0.25"), ha="right", va="top", fontsize=9)
    print(case, "x", np.round(x, 3), "F/q", np.round(F, 4), "G/q", np.round(G, 4), "A/q", np.round(A, 4), "D/q", np.round(Dd, 5))
axs[0].set_ylabel("Inward margin flux / load [-]", fontweight="bold")
if check_figure is not None:
    check_figure(fig)
fig.savefig("fig_thread.png", dpi=200)
fig.savefig("fig_thread.pdf")
print("wrote fig_thread.png/.pdf")
