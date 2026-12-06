"""Transient of run IQs,in_DQs,in (Tofelde et al., 2019): width, slope, inlet bed.

Inputs (roles)
    supplement_IQs_DQs.csv   MEASURED by the experimenters every 10 min and
                             published in the paper's supplement: bed height at
                             the inlet and the outlet [cm], slope [m/m] =
                             (inlet - outlet) / 4 m, Qs,out [mL/s].
    fig6e_width_10min.csv    READ FROM FIG. 6e by digitize_fig6e_width.py:
    fig6e_width_digitized.csv  mean WETTED width over 1200 cross sections in
                             the upstream box of the flume (paper Fig. 2b,d),
                             from overhead photos every 20 s.

Forcing (paper Table 1): Qw = 95 mL/s throughout; Qs,in = 1.3 mL/s for
0-240 min, 2.6 mL/s for 240-480 min, 1.3 mL/s after 480 min.

Choices of mine (proposals, each printed below)
    BEFORE window  : 180 <= t < 240 min (last hour before the supply doubled).
    LATE window    : 420 <= t < 480 min (last hour of doubled supply).
    Half-response time: first 10-min sample after 240 min at which the
    quantity has covered half of the change from its value at 240 min (slope,
    inlet height) or from the BEFORE mean (width) to the LATE mean.
    Width is reported as a 10-min bin mean of the digitized trace.

Output: transient_table.txt (printed too) and transient.png / transient.pdf.
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
try:
    from figcheck import check_figure
except ImportError:
    check_figure = None

BEFORE = (180, 240)
LATE = (420, 480)
T_ON, T_OFF = 240, 480


def wmean(t, v, win):
    m = (t >= win[0]) & (t < win[1]) & np.isfinite(v)
    return v[m].mean(), v[m].std(ddof=1), int(m.sum())


def half_time(t, v, v0, v1):
    target = v0 + 0.5 * (v1 - v0)
    m = (t > T_ON) & (t <= T_OFF)
    sgn = np.sign(v1 - v0)
    hit = np.where(m & (sgn * (v - target) >= 0))[0]
    return t[hit[0]] - T_ON if hit.size else np.nan


def main():
    s = pd.read_csv(os.path.join(HERE, "supplement_IQs_DQs.csv"), comment="#")
    s = s.groupby("t_min", as_index=False).mean()   # t = 570 appears twice
    w10 = np.loadtxt(os.path.join(HERE, "fig6e_width_10min.csv"), delimiter=",")
    wf = np.loadtxt(os.path.join(HERE, "fig6e_width_digitized.csv"), delimiter=",")
    t = s.t_min.values.astype(float)
    S = (s.z_inlet_cm - s.z_outlet_cm).values / 400.
    zin = s.z_inlet_cm.values; zout = s.z_outlet_cm.values
    qso = s.Qs_out_mLs.values
    tw, w = w10[:, 0], w10[:, 1]

    lines = []
    p = lines.append
    p("Run IQs,in_DQs,in, Tofelde et al. (2019). Qs,in doubled 1.3 -> 2.6 mL/s at 240 min, Qw = 95 mL/s.")
    p("Slope, inlet and outlet heights, Qs,out: MEASURED (supplement table), 10-min samples.")
    p("Width: READ FROM FIG. 6e (wetted width, mean of 1200 cross sections), 10-min bin means.")
    p(f"BEFORE window {BEFORE} min, LATE window {LATE} min (my choice). Mean, 1 s.d. of samples, n.")
    p("")
    p(f"{'quantity':34s} {'BEFORE':>18s} {'LATE':>18s} {'LATE/BEFORE':>11s}")
    out = {}
    for name, tt, v in [("slope S [m/m]", t, S),
                        ("inlet bed height [cm]", t, zin),
                        ("outlet bed height [cm]", t, zout),
                        ("Qs,out [mL/s]", t, qso),
                        ("wetted width (Fig. 6e) [cm]", tw, w)]:
        a = wmean(tt, v, BEFORE); b = wmean(tt, v, LATE)
        out[name] = (a, b)
        p(f"{name:34s} {a[0]:8.3f} ({a[1]:.3f},{a[2]:2d}) {b[0]:8.3f} ({b[1]:.3f},{b[2]:2d}) {b[0]/a[0]:11.3f}")
    p("")
    p("Single samples at the switch (supplement): t=240: inlet %.1f cm, outlet %.1f cm, S %.4f;"
      % (zin[t == 240][0], zout[t == 240][0], S[t == 240][0]))
    p("   t=480: inlet %.1f cm, outlet %.1f cm, S %.4f;  ratio S(480)/S(240) = %.3f; inlet rise %.1f cm"
      % (zin[t == 480][0], zout[t == 480][0], S[t == 480][0], S[t == 480][0] / S[t == 240][0],
         zin[t == 480][0] - zin[t == 240][0]))
    p("Width peak (10-min bins, 240-480 min): %.1f cm at t = %.0f min (read from figure)"
      % (np.nanmax(w[(tw > 240) & (tw < 480)]), tw[(tw > 240) & (tw < 480)][np.nanargmax(w[(tw > 240) & (tw < 480)])]))
    p("Width drops > 10 cm between consecutive 10-min bins (any time), t_mid of the later bin:")
    dw = np.diff(w)
    p("   " + ", ".join(f"{tw[i+1]:.0f} min ({dw[i]:+.1f} cm)" for i in np.where(dw < -10)[0]))
    p("")
    p("Half-response time after 240 min (first 10-min sample past half of BEFORE->LATE change):")
    p("   slope: %.0f min (from S(240) to LATE mean)" % half_time(t, S, S[t == 240][0], out["slope S [m/m]"][1][0]))
    p("   inlet bed height: %.0f min (from z(240) to LATE mean)" % half_time(t, zin, zin[t == 240][0], out["inlet bed height [cm]"][1][0]))
    p("   wetted width: %.0f min (from BEFORE mean to LATE mean; bin t_mid)" % half_time(tw, w, out["wetted width (Fig. 6e) [cm]"][0][0], out["wetted width (Fig. 6e) [cm]"][1][0]))
    p("")
    p("GRLP ratios for Qs x2 at constant Qw (as stated by AW: Qs ~ Q S ; b ~ Q S^(7/6)):")
    p("   S2/S1 = 2.000 ; b2/b1 = 2^(7/6) = %.3f" % 2 ** (7 / 6))
    rS = out["slope S [m/m]"][1][0] / out["slope S [m/m]"][0][0]
    p("   b ratio GRLP would give for the OBSERVED slope ratio %.3f: %.3f^(7/6) = %.3f" % (rS, rS, rS ** (7 / 6)))
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "transient_table.txt"), "w").write(txt + "\n")

    # ---- figure ----
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "font.size": 10})
    fig, axs = plt.subplots(3, 1, figsize=(6.5, 7.0), sharex=True)
    for ax in axs:
        for tv in (T_ON, T_OFF):
            ax.axvline(tv, color="0.6", lw=1, ls="--", zorder=0)
    ax = axs[0]
    ax.plot(wf[:, 0], wf[:, 1], color="0.7", lw=0.8)
    ax.plot(tw, w, color="k", lw=2.2)
    ax.set_ylabel("Wetted width [cm]", fontweight="bold")
    ax.set_ylim(0, 70)
    ax.text(250, 66, "Q$_{s,in}$ doubled", fontsize=9, va="top")
    ax.text(490, 66, "Q$_{s,in}$ restored", fontsize=9, va="top")
    ax.text(560, 3, "black: 10-min mean", fontsize=9, color="k")
    ax.text(5, 3, "trace read from Fig. 6e", fontsize=9, color="0.45")
    ax = axs[1]
    ax.plot(t, S, color="k", lw=2.2, marker="o", ms=3)
    ax.set_ylabel("Slope [m m$^{-1}$]", fontweight="bold")
    ax.set_ylim(0.048, 0.082)
    ax = axs[2]
    ax.plot(t, zin, color="k", lw=2.2)
    ax.set_ylabel("Inlet bed height [cm]", fontweight="bold")
    ax.set_ylim(29, 34.5)
    ax.set_xlabel("Experiment runtime [min]", fontweight="bold")
    ax.set_xlim(0, 725)
    fig.align_ylabels(axs)
    fig.tight_layout()
    if check_figure is not None:
        print("\nfigcheck:")
        check_figure(fig)
    fig.savefig(os.path.join(HERE, "transient.png"), dpi=200)
    fig.savefig(os.path.join(HERE, "transient.pdf"))


if __name__ == "__main__":
    main()
