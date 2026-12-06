"""
Figure: filling length L_fill = Q_x / I against the thread's share of the discharge, every active
thread in every 2-cm section, case B of threads_test.py (smoothing 10 mm, prominence 1 mm, one
stage, k_s 6.8 D, G 0.25, zone h >= 0.6 h_max, Wong-Parker). Left: DEM 1 (151210, 95 mL/s);
right: DEM 2 (151121, 126 mL/s). Black: main thread (largest discharge; share 1 where the
section holds one thread); gray: minor threads; a gray line joins each minor thread to the
main thread of its section. Threads with I <= 0 (no L_fill) are not drawn; their number is printed.
Run: python fig_threads_test.py  ->  fig_threads_test.png, .pdf
"""
import os
import sys
import io
import contextlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
from figstyle import use_style
try:
    from figcheck import check_figure
except ImportError:
    check_figure = None

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(os.path.join(HERE, "threads_test.py")).read().split("# ================= detailed cases")[0]


def threads(dem2):
    sys.argv = ["threads_test.py"] + (["dem2"] if dem2 else [])
    ns = {}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(SRC, ns)
    P = dict(ns["DEFAULT"], prom=0.001)
    return ns["run"](P)


print(__doc__)
use_style()
fig, axs = plt.subplots(1, 2, figsize=(9.0, 4.0), sharey=True, constrained_layout=True)
for ax, dem2, name in zip(axs, (False, True), ("DEM 1 (151210)", "DEM 2 (151121)")):
    secs = threads(dem2)
    nneg = 0
    for s in secs:
        act = [t for t in s if t.get("active")]
        nneg += sum(1 for t in act if not np.isfinite(t["L"]))
        m = [t for t in act if t["main"]]
        if not m or not np.isfinite(m[0]["L"]):
            continue
        for t in act:
            if not t["main"] and np.isfinite(t["L"]):
                ax.plot([m[0]["share"], t["share"]], [m[0]["L"], t["L"]], color="0.6", lw=1.5, zorder=1)
    mains = [(t["share"], t["L"]) for s in secs for t in s if t.get("active") and t["main"] and np.isfinite(t["L"])]
    minors = [(t["share"], t["L"]) for s in secs for t in s if t.get("active") and not t["main"] and np.isfinite(t["L"])]
    ax.plot(*zip(*mains), "o", ms=7, mfc="k", mec="k", ls="none", zorder=3)
    ax.plot(*zip(*minors), "o", ms=7, mfc="0.55", mec="0.3", ls="none", zorder=3)
    print("%s: main %d, minor %d threads drawn; %d threads with I <= 0 not drawn" % (name, len(mains), len(minors), nneg))
    ax.set_yscale("log")
    ax.set_xlim(-0.03, 1.08)
    ax.set_ylim(0.15, 60)
    ax.set_xlabel("Share of the discharge [-]", fontweight="bold")
    ax.text(0.03, 0.04, name, transform=ax.transAxes, fontsize=10)
    ax.text(0.50, 0.93, "minor\nthreads", transform=ax.transAxes, color="0.4", fontsize=10, fontweight="bold", ha="left", va="top")
    ax.text(0.97, 0.93, "main\nthreads", transform=ax.transAxes, color="k", fontsize=10, fontweight="bold", ha="right", va="top")
axs[0].set_ylabel("Filling length $L_\\mathrm{fill}$ [m]", fontweight="bold")
if check_figure:
    check_figure(fig)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, "fig_threads_test." + ext), dpi=150)
