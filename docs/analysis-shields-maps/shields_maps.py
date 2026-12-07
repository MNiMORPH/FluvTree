"""
Shields stress from the ANUGA flow fields (AW, 2026-12-07: "compute the new Shields stresses";
maps of shear stress and Shields stress in the experiments and in the field).

INPUTS (fields saved by two agents; ANUGA 4.1.0, steady flow):
  lab schematic  ../analysis-bar-field/derived/sch_Q95_ks6.8_fields.npz   (staggered bars, 95 mL/s)
  lab scan       ../analysis-bar-field/derived/scan_Q95_ks6.8_fields.npz  (the scanned bed, 95 mL/s)
  field          ../analysis-bar-field-fieldscale/derived/base_Q{50,100,200,400,800}_fields.npz
                 (gravel, S 0.005, D 45 mm, staggered bars; Q in m3/s; bar tops covered from Q ~ 200)
DEFINITIONS:
  tau   bed shear stress from the ANUGA velocity, tau = rho g n^2 |u|^2 / h^(1/3) [Pa] (as saved)
  theta Shields stress tau / ((rho_s - rho) g D); theta_c = 0.0495 (GRLP's value)
  "transporting" = theta > theta_c (AW, 2026-12-07: report the plain Shields stress, not over critical)
  tau_ds the depth-slope product rho g h S, for comparison (lab fields carry it; field: S = 0.005)
Statistics over WET cells (h > 1e-5 m lab, > 1e-3 m field), and over transporting cells.
Run: /home/awickert/anaconda3/bin/python shields_maps.py
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
try:
    from figstyle import use_style
    use_style()
except ImportError:
    pass

TC = 0.0495
L = "../analysis-bar-field/derived/"
F = "../analysis-bar-field-fieldscale/derived/"
cases = [("lab schematic, 95 mL/s", L + "sch_Q95_ks6.8_fields.npz", 1e-5, 1e3, "mm"),
         ("lab scan, 95 mL/s", L + "scan_Q95_ks6.8_fields.npz", 1e-5, 1e3, "mm")]
for Q in (50, 100, 200, 400, 800):
    cases.append(("field, %d m3/s" % Q, F + "base_Q%d_fields.npz" % Q, 1e-3, 1.0, "m"))
print(__doc__)
print("%-24s %8s | %-24s | %-22s | %8s | %-22s | %s" % (
    "case", "wet", "Shields q10 q50 q90", "tau / tau_ds q10 q50 q90", "share>tc", "Shields on transporting", "depth q50 [" + "mm|m]"))
rows = {}
for lab, f, hmin, sc, un in cases:
    d = np.load(f)
    h, th = d["h"], d["theta"]
    wet = np.isfinite(th) & (h > hmin)
    st = th[wet]
    if "tau_ds" in d.files:
        r = (d["tau"] / np.where(d["tau_ds"] > 0, d["tau_ds"], np.nan))[wet]
    else:                                    # the saved field ratio is zero outside the agent's window
        r = (d["tau"] / (1000.0 * 9.81 * np.where(h > 0, h, np.nan) * 0.005))[wet]
    r = r[np.isfinite(r)]
    tr = st[st > TC]
    print("%-24s %8d | %6.3f %6.3f %6.3f       | %6.2f %6.2f %6.2f       | %8.2f | %6.3f %6.3f %6.3f     | %.2f %s" % (
        lab, wet.sum(), *np.percentile(st, [10, 50, 90]), *np.percentile(r, [10, 50, 90]), np.mean(st > TC),
        *(np.percentile(tr, [10, 50, 90]) if tr.size else (np.nan,) * 3), np.median(h[wet]) * sc, un))
    rows[lab] = d

def panel(ax, d, hmin, sc, title, scale, norm):
    X, Y = d["X"] * sc, d["Y"] * sc
    st = np.where((d["h"] > hmin) & np.isfinite(d["theta"]), d["theta"] / scale, np.nan)
    m = ax.pcolormesh(X, Y, st, norm=norm, cmap="viridis", shading="auto")
    ax.contour(X, Y, d["z"] - np.nanmean(d["z"], axis=0, keepdims=True), levels=6, colors="0.5", linewidths=0.4)
    ax.set_aspect("equal")
    ax.text(0.01, 1.02, title, transform=ax.transAxes, fontsize=9, fontweight="bold")
    return m

sel = [("lab scan, 95 mL/s", 1e-5, 1e3, "Laboratory, scanned bed (95 mL/s)"),
       ("lab schematic, 95 mL/s", 1e-5, 1e3, "Laboratory, staggered bars (95 mL/s)"),
       ("field, 100 m3/s", 1e-3, 1.0, "Field, staggered bars, bar tops dry (100 m3/s)"),
       ("field, 800 m3/s", 1e-3, 1.0, "Field, staggered bars, bar tops covered (800 m3/s)")]
for fname, scale, norm, label in (
        ("fig_shields_maps", 1.0, LogNorm(0.005, 1.0), "Shields stress, theta [-]"),
        ("fig_shields_ratio_maps", TC, LogNorm(0.1, 20), "Shields stress / critical Shields stress, theta / theta_c [-]")):
    fig, axs = plt.subplots(4, 1, figsize=(10, 9), constrained_layout=True)
    for ax, (k, hmin, sc, title) in zip(axs, sel):
        m = panel(ax, rows[k], hmin, sc, title, scale, norm)
        u = "mm" if sc == 1e3 else "m"
        ax.set_xlabel("Down-valley distance [%s]" % u, fontweight="bold")
        ax.set_ylabel("Across [%s]" % u, fontweight="bold")
    cb = fig.colorbar(m, ax=axs, shrink=0.6)
    cb.set_label(label, fontweight="bold")
    fig.savefig(fname + ".png", dpi=150)
    fig.savefig(fname + ".pdf")
    plt.close(fig)
print("\nfigures: fig_shields_maps.png (theta), fig_shields_ratio_maps.png (theta / theta_c, theta_c = %.4f);"
      " gray lines: bed contours; white: dry" % TC)
