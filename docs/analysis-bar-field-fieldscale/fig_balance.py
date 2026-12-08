"""Margin flux balance against its controlling variables (G = r / sqrt(theta), l_d = lambda G; margin frame).
Run after collect.py: /home/awickert/anaconda3/bin/python -I fig_balance.py  -> fig_balance.png / .pdf
(a) base stage series against the median depth over the bar tops / bar relief: net inward flux over load at
    the margin lines, F/q (black), and its gravity part G/q (gray).
(b) all bar-field thread sections bounded by threshold lines on both sides, binned by the section-mean
    theta / theta_c: the share of sections whose margins together cut (widening, black) and the
    load-weighted widening index Wi = sum(F_L + F_R) / sum(q_L + q_R) (gray).
(c) the same against the thread's b_perp / h_mean.
(d) Exner imbalance of the reach, mean |div q| L / mean q, base stage series (black).
Bins with fewer than 20 sections are not drawn (PROPOSED).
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
S = sorted([json.load(open(f)) for f in glob.glob("derived/base_Q*_summary.json")], key=lambda s: s["Q"])
TV = dict(np.load("derived/pooled_threads.npz", allow_pickle=True))
bar = np.ones(len(TV["tag"]), bool)   # pooled_threads.npz holds the bar-field runs only (collect.py POOL)


def binned(key, edges):
    xs, share, Wi = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = bar & (TV[key] >= lo) & (TV[key] < hi)
        if m.sum() < 20:
            continue
        xs.append(np.median(TV[key][m]))
        share.append(np.mean(TV["Fsum"][m] > 0))
        Wi.append(TV["Fsum"][m].sum() / TV["qsum"][m].sum())
    return np.array(xs), np.array(share), np.array(Wi)


fig, axs = plt.subplots(2, 2, figsize=(8.0, 6.4), constrained_layout=True)
ax = axs[0, 0]
x = np.array([s["bartop_h_over_H"] for s in S])
F = np.array([s["margin_Gr_ld"]["F_q"] for s in S])
G = np.array([s["margin_Gr_ld"]["G_q"] for s in S])
ax.axhline(0, color="0.75", lw=0.8)
ax.plot(x, F, "-o", color="k", lw=2.5, ms=4)
ax.plot(x, G, "-o", color="0.55", lw=2.5, ms=4)
ax.set_xlabel("Depth over bar tops / bar relief [-]", fontweight="bold")
ax.set_ylabel("Inward margin flux / load [-]", fontweight="bold")
ax.set_ylim(-0.85, 0.45)
ax.text(x[2] + 0.03, F[2] - 0.02, "net", fontweight="bold", va="top", ha="left")
ax.text(x[3] + 0.04, G[3] - 0.05, "gravity", fontweight="bold", color="0.4", va="top", ha="left")

for ax, key, edges, lab in ((axs[0, 1], "thM", [1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 2.0], r"Thread $\mathbf{\theta / \theta_c}$, section mean [-]"),
                            (axs[1, 0], "bh", [0, 20, 40, 60, 80, 100, 150, 1e9], "Thread width / mean depth [-]")):
    xs, sh, Wi = binned(key, edges)
    ax.axhline(0, color="0.75", lw=0.8)
    ax.axhline(0.5, color="0.75", lw=0.8, ls=":")
    ax.plot(xs, sh, "-o", color="k", lw=2.5, ms=4)
    ax.plot(xs, Wi, "-o", color="0.55", lw=2.5, ms=4)
    ax.set_xlabel(lab, fontweight="bold")
    ax.set_ylabel("Widening share; index [-]", fontweight="bold")
    ax.set_ylim(-1.0, 1.0)
    ax.text(xs[0], sh[0] + 0.07, "share of threads widening", fontweight="bold", va="bottom", ha="left")
    ax.text(xs[-1], Wi[-1] - 0.08, "widening index", fontweight="bold", color="0.4", va="top", ha="right")
ax = axs[1, 1]
E = np.array([1.0 / s["lE_over_L"]["Gr_ld"] for s in S])
ax.plot(x, E, "-o", color="k", lw=2.5, ms=4)
ax.set_xlabel("Depth over bar tops / bar relief [-]", fontweight="bold")
ax.set_ylabel(r"Exner imbalance $\mathbf{\overline{|\nabla \cdot q|}\,L / \overline{q}}$ [-]", fontweight="bold")
ax.set_ylim(0, 1.15 * E.max())
for a in axs.flat:
    a.tick_params(labelsize=9)
if check_figure is not None:
    check_figure(fig)
fig.savefig("fig_balance.png", dpi=200)
fig.savefig("fig_balance.pdf")
print("wrote fig_balance.png/.pdf")
print("(a) x", np.round(x, 3), "F/q", np.round(F, 3), "G/q", np.round(G, 4))
print("(d) Exner imbalance", np.round(E, 1))
for key, edges in (("thM", [1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 2.0]), ("bh", [0, 20, 40, 60, 80, 100, 150, 1e9])):
    xs, sh, Wi = binned(key, edges)
    print(key, "bin medians", np.round(xs, 3), "share widening", np.round(sh, 3), "Wi", np.round(Wi, 3))
