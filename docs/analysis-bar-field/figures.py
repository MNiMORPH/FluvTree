"""Figures of the bar fields and their ANUGA flow, for the reference runs (Q 95 mL/s, k_s 6.8 D).

Run: /home/awickert/anaconda3/envs/anuga/bin/python -I figures.py
Input: derived/sch_Q95_ks6.8_fields.npz, derived/scan_Q95_ks6.8_fields.npz (analyze.py --save).
Output: fig_bed.png/pdf, fig_flow.png/pdf (depth and velocity), fig_shields.png/pdf,
fig_ratio_DS.png/pdf, fig_angle.png/pdf, fig_exner.png/pdf, fig_margin_angles.png/pdf.
Maps: perceptually uniform sequential colormaps (cividis, viridis) for magnitudes; a diverging map
(RdBu_r) centered on zero for signed fields (flow angle, Exner tendency), clipped at the 2nd and
98th percentiles of the wet cells (PROPOSED). Only the analysis window is drawn.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
try:
    from figstyle import use_style
    from figcheck import check_figure
    use_style()
except ImportError:
    check_figure = None

G_SHOW = 0.25
F = {k: dict(np.load("derived/%s_Q95_ks6.8_fields.npz" % k)) for k in ("sch", "scan")}
LABEL = {"sch": "Schematic bar field", "scan": "Scanned bed (Savi-type run, DEM 0008)"}


YCROP = {"sch": (-1, 99), "scan": (0.95, 1.58)}   # scan: the valley and its wall feet (PROPOSED view)


def crop(d, f, k=None):
    w = d["win"].astype(bool)
    cols = np.where(w.any(axis=0))[0]
    yy = d["Y"][:, 0]
    k = k or ("sch" if float(d["X"].min()) < 0.3 * float(d["lam"]) else "scan")
    rows = np.where((yy >= YCROP[k][0] * float(d["lam"])) & (yy <= YCROP[k][1] * float(d["lam"])))[0]
    sl = (slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1))
    return d["X"][sl], d["Y"][sl], f[sl]


def maps(name, fields, cmap, clabel, signed=False, vec=False):
    fig, axs = plt.subplots(2, 1, figsize=(10, 9.0), constrained_layout=True, gridspec_kw=dict(height_ratios=[0.32, 0.68]))
    for ax, k in zip(axs, ("sch", "scan")):
        d = F[k]
        X, Y, Z = crop(d, fields(d))
        wet = crop(d, d["h"])[2] > 1e-4
        vals = Z[wet] if wet.any() else Z.ravel()
        if signed:
            vmax = np.nanpercentile(np.abs(vals), 98)
            vmin = -vmax
        else:
            vmin, vmax = np.nanpercentile(vals, [2, 98])
        Zm = np.ma.masked_where(~wet, Z) if name != "bed" else Z
        im = ax.pcolormesh(X, Y, Zm, cmap=cmap, vmin=vmin, vmax=vmax, shading="auto")
        if name != "bed":
            ax.contour(X, Y, crop(d, d["zp"])[2] * 1e3, levels=np.arange(-12, 13, 2), colors="0.35", linewidths=0.4)
        if vec:
            s = 8
            U, V = crop(d, d["u"])[2], crop(d, d["v"])[2]
            U, V = np.ma.masked_where(~wet, U), np.ma.masked_where(~wet, V)
            ax.quiver(X[::s, ::s], Y[::s, ::s], U[::s, ::s], V[::s, ::s], color="k", scale=8, width=0.0015)
        ax.set_aspect("equal")
        ax.set_xlabel("Down-valley distance [m]", fontweight="bold")
        ax.set_ylabel("Across [m]", fontweight="bold")
        ax.text(0.0, 1.02, LABEL[k], transform=ax.transAxes, fontweight="bold")
        cb = fig.colorbar(im, ax=ax, shrink=0.9)
        cb.set_label(clabel, fontweight="bold")
    if check_figure is not None:
        check_figure(fig)
    for ext in ("png", "pdf"):
        fig.savefig("fig_%s.%s" % (name, ext), dpi=150)
    plt.close(fig)


maps("bed", lambda d: d["zp"] * 1e3, "cividis", "Bed above the fitted plane [mm]")
maps("flow", lambda d: d["h"] * 1e3, "viridis", "Depth [mm]", vec=True)
maps("shields", lambda d: d["theta"], "viridis", "Shields stress [-]")
maps("ratio_DS", lambda d: np.log2(np.maximum(d["tau"], 1e-12) / np.maximum(d["tau_ds"], 1e-12)), "RdBu_r",
     "log$_2$($\\tau$ / $\\rho g h S$) [-]", signed=True)
maps("angle", lambda d: d["phi"], "RdBu_r", "Flow angle from down-valley [deg]", signed=True)
maps("exner", lambda d: d["E_G%.2f" % G_SHOW] * 1e6, "RdBu_r",
     "Exner tendency, G = %.2f [$\\mu$m/s of solids]" % G_SHOW, signed=True)

# flow angle up the flank on margins against the angle needed: cumulative distributions
fig, ax = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
xs_lab = []
for k, col in (("sch", "0.55"), ("scan", "k")):
    d = F[k]
    M = d["win"].astype(bool) & (d["q"] > 0) & (np.abs(d["dzdy"]) >= 0.02)
    phi_up = (d["phi"] * np.sign(d["dzdy"]))[M]
    v = np.sort(phi_up)
    p = np.arange(1, v.size + 1) / v.size
    ax.plot(v, p, color=col, lw=2.5)
    i = np.searchsorted(p, 0.75)
    xs_lab.append((v[i], p[i], {"sch": "schematic", "scan": "scanned bed"}[k], col))
for G, ls in ((0.25, (0, (4, 3))), (0.88, (0, (1, 2)))):
    reqs = []
    for k in ("sch", "scan"):
        d = F[k]
        M = d["win"].astype(bool) & (d["q"] > 0) & (np.abs(d["dzdy"]) >= 0.02)
        reqs.append(np.median(np.degrees(np.arcsin(np.clip(G * np.abs(d["dzdy"][M]), 0, 1)))))
    r = np.mean(reqs)
    ax.axvline(r, color="0.3", lw=1.5, ls=ls)
    ax.text(r + 0.4 if G == 0.88 else r - 0.4, 0.05, "median needed, G = %.2f" % G, rotation=90, va="bottom", ha="left" if G == 0.88 else "right", color="0.3")
lo, hi = -30, 30
ax.set_xlim(lo, hi)
ax.set_ylim(0, 1)
for ln in ax.lines[:2]:
    ln.set_gid("clip-ok")   # the tails beyond +-30 deg are cut on purpose; their shares are in derived/*.out
ax.text(-27, 0.45, "schematic", color="0.55", ha="left", va="bottom", fontweight="bold", rotation=62)
ax.text(-13, 0.50, "scanned bed", color="k", ha="left", va="bottom", fontweight="bold", rotation=50)
ax.set_xlabel("Flow angle up the flank on bar margins [deg]", fontweight="bold")
ax.set_ylabel("Cumulative fraction of margin cells [-]", fontweight="bold")
if check_figure is not None:
    check_figure(fig)
for ext in ("png", "pdf"):
    fig.savefig("fig_margin_angles.%s" % ext, dpi=150)
print("figures written")
