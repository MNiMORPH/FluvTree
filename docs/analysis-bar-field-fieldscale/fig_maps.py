"""Maps of one run (default the base case): detrended bed, Shields stress over critical, flow angle,
Exner tendency (G = r / sqrt(theta), l_d = lambda G). The threshold line (theta = theta_c) in black on each.
Run: /home/awickert/anaconda3/bin/python -I fig_maps.py [TAG]   (needs derived/TAG_fields.npz from
analyze_field.py --save). Writes fig_maps_TAG.png and .pdf.
Colormaps (perceptually uniform): cividis (bed), magma (Shields), and the diverging 'coolwarm'
(Moreland 2009) for the signed fields, symmetric about zero; the Exner color range is clipped at the
2nd and 98th percentiles of |E| in the window (PROPOSED, so that a few grid-scale extremes do not wash it out).
"""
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

tag = sys.argv[1] if len(sys.argv) > 1 else "base_Q200"
d = np.load(os.path.join("derived", tag + "_fields.npz"))
use_style()
X, Y = d["X"], d["Y"]
L = float(d["L"])
x0, x1 = 0.75 * L, 2.9 * L
cols = (X[0] >= x0) & (X[0] <= x1)
ext = (X[0, cols][0], X[0, cols][-1], Y[0, 0], Y[-1, 0])
S_V = 0.005
zp = d["z"] + S_V * X
theta = d["theta"] / 0.0495
phi = np.where(d["h"] > 0.01, d["phi"], np.nan)
E = d["E_Gr"]
win = d["win"].astype(bool)
emax = np.percentile(np.abs(E[win]), 98)
amax = 45.0
panels = [(zp, "cividis", None, None, "Bed above\nvalley plane [m]"),
          (theta, "magma", 0, 2.0, r"$\mathbf{\theta / \theta_c}$ [-]"),
          (phi, "coolwarm", -amax, amax, "Flow angle from\ndown valley [deg]"),
          (E * 1e6, "coolwarm", -emax * 1e6, emax * 1e6, "Exner tendency\n[$\\mathbf{10^{-6}}$ m/s]")]
fig, axs = plt.subplots(4, 1, figsize=(7.5, 7.6), constrained_layout=True)
for ax, (f, cm, lo, hi, lab) in zip(axs, panels):
    im = ax.imshow(f[:, cols], origin="lower", extent=ext, cmap=cm, vmin=lo, vmax=hi, aspect="equal", interpolation="nearest")
    ax.contour(X[:, cols], Y[:, cols], theta[:, cols], levels=[1.0], colors="k", linewidths=1.0)
    cb = fig.colorbar(im, ax=ax, shrink=0.95, pad=0.01)
    cb.set_label(lab, fontweight="bold", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax.set_ylabel("Across [m]", fontweight="bold")
    ax.tick_params(labelsize=8)
axs[-1].set_xlabel("Down valley [m]", fontweight="bold")
for ax in axs[:-1]:
    ax.set_xticklabels([])
if check_figure is not None:
    check_figure(fig)
fig.savefig("fig_maps_%s.png" % tag, dpi=200)
fig.savefig("fig_maps_%s.pdf" % tag)
print("wrote fig_maps_%s.png/.pdf; Exner color limit %.3g m/s" % (tag, emax))
