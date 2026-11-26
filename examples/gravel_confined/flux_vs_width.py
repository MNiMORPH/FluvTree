"""
Gravel transport against channel width, from the closure alone (no solver).

At fixed water discharge, slope and grain size, the fixed-width transport law of
Wickert and Schildgen (2019), Sect. 2.2, gives the sediment discharge of a channel of
any width ``b``. Three widths organize the curve:

- the threshold width, which the channel forms on its own
  (``GravelClosure.channel_width``). There the Shields stress is ``(1 + epsilon)``
  times the threshold of motion and the fixed-width law meets the self-formed law
  ``Q_s = k_Qs Q S**(7/6)`` (``GravelClosure.sediment_discharge``);
- narrower than that (a channel between valley walls, or an engineered one), the flow
  is deeper and the same discharge and slope carry more gravel;
- wider than that, the flow is shallower and carries less, until at
  ``(1 + epsilon)**(5/3)`` times the threshold width the bed is at the threshold of
  motion and transport stops.

Run:  python flux_vs_width.py     (writes flux_vs_width.png next to this file)
"""

import os
import sys

import numpy as np
from scipy.optimize import brentq

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))

from fluvtree.closures.gravel import GravelClosure

# --------------------------------------------------------------------------- #
# Parameters (all chosen for illustration; none is a measurement)
# --------------------------------------------------------------------------- #

Q = 100.0                   # water discharge [m^3/s]
S = 0.005                   # channel slope [-]
D = 0.03                    # gravel grain size [m]
B_MIN = 30.0                # narrowest width drawn [m]
B_MAX_OVER_THRESHOLD = 1.6  # widest width drawn / threshold width
N_WIDTHS = 2000             # number of widths evaluated between the two

CLOSURE = GravelClosure(D=D)
BLUE, ORANGE, INK, MUTED = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e"


def main():
    c = CLOSURE
    print("INPUTS")
    for name, value, what in (
            ("Q", "%g m^3/s" % Q, "water discharge"),
            ("S", "%g" % S, "channel slope"),
            ("D", "%g m" % D, "gravel grain size"),
            ("B_MIN", "%g m" % B_MIN, "narrowest width drawn"),
            ("B_MAX_OVER_THRESHOLD", "%g" % B_MAX_OVER_THRESHOLD,
             "widest width drawn / threshold width"),
            ("N_WIDTHS", "%d" % N_WIDTHS, "widths evaluated, evenly spaced"),
            ("closure", "rho_s = %g, rho = %g kg/m^3, g = %g m/s^2, epsilon = %g, "
             "tau*_c = %g, phi = %g" % (c.rho_s, c.rho, c.g, c.epsilon, c.tau_star_c,
                                        c.phi), "GravelClosure defaults")):
        print("  %-20s = %-12s %s" % (name, value, what))
    print()
    print("DEFINITIONS")
    print("  Q_s(b)      GravelClosure.sediment_discharge_fixed_width(Q, S, b) "
          "[m^3/s], volume of grains, no pores")
    print("  Q_s_self    GravelClosure.sediment_discharge(Q, S): the self-formed "
          "(threshold-width) law k_Qs Q S^(7/6)")
    print("  b_threshold GravelClosure.channel_width(Q, S): the self-formed width")
    print("  b_stop      (1 + epsilon)^(5/3) x b_threshold: the width at which "
          "transport stops")
    print("  b_stop_num  root in b of shields_stress_fixed_width(Q, S, b) = tau*_c "
          "(scipy brentq), an independent check of b_stop")
    print("  tau*/tau*_c GravelClosure.shields_stress_fixed_width(Q, S, b) / tau*_c")
    print("  h           GravelClosure.flow_depth_fixed_width(Q, S, b) [m]")
    print()

    b_t = float(c.channel_width(Q, S))
    Q_s_self = float(c.sediment_discharge(Q, S))
    b_stop = (1.0 + c.epsilon) ** (5 / 3.0) * b_t
    b_stop_num = brentq(lambda b: float(c.shields_stress_fixed_width(Q, S, b))
                        - c.tau_star_c, b_t, 10.0 * b_t, xtol=1e-12, rtol=1e-14)
    b = np.linspace(B_MIN, B_MAX_OVER_THRESHOLD * b_t, N_WIDTHS)
    Q_s = c.sediment_discharge_fixed_width(Q, S, b)

    def row(label, width):
        print("  %-12s b = %8.3f m   Q_s = %.6e m^3/s   Q_s / Q_s_self = %.4f   "
              "tau*/tau*_c = %.4f   h = %.3f m" % (
                  label, width, float(c.sediment_discharge_fixed_width(Q, S, width)),
                  float(c.sediment_discharge_fixed_width(Q, S, width)) / Q_s_self,
                  float(c.shields_stress_fixed_width(Q, S, width)) / c.tau_star_c,
                  float(c.flow_depth_fixed_width(Q, S, width))))

    print("RESULTS")
    print("  Q_s_self = %.6e m^3/s" % Q_s_self)
    row("B_MIN", B_MIN)
    row("b_threshold", b_t)
    row("b_stop", b_stop)
    print("  Q_s(b_threshold) / Q_s_self - 1 = %.3g  (the two laws meet)" % (
        float(c.sediment_discharge_fixed_width(Q, S, b_t)) / Q_s_self - 1.0))
    print("  b_stop / b_threshold = %.6f = (1 + epsilon)^(5/3);  "
          "b_stop_num / b_stop - 1 = %.3g" % (b_stop / b_t, b_stop_num / b_stop - 1.0))
    print("  Q_s is zero at every evaluated width >= b_stop: %s" % bool(
        np.all(Q_s[b >= b_stop] == 0.0)))

    # ---- figure ----
    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    ax.grid(color="#ededed", lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    scale = 1e3                                     # m^3/s -> 10^-3 m^3/s
    ax.plot(b, scale * Q_s, color=BLUE, lw=2,
            label="fixed-width law, $Q_s(b)$")
    ax.axhline(scale * Q_s_self, color=ORANGE, lw=1.6, ls=(0, (5, 2)),
               label="self-formed law, $k_{Q_s} Q S^{7/6}$")
    ax.plot([b_t], [scale * Q_s_self], ls="none", marker="o", ms=9, mfc="white",
            mec=INK, mew=1.6, zorder=5,
            label="threshold (self-formed) width: %.1f m" % b_t)
    ax.plot([b_stop], [0.0], ls="none", marker="s", ms=8, mfc=INK, mec=INK,
            zorder=5, clip_on=False,
            label="transport stops: $(1+\\epsilon)^{5/3}$ x threshold width "
                  "= %.1f m" % b_stop)
    ax.text(0.5 * (B_MIN + b_t), 0.5 * scale * Q_s_self,
            "narrower: deeper flow,\nmore transport", ha="center", va="center",
            fontsize=9, color=MUTED)
    ax.text(0.5 * (b_t + b[-1]), 1.15 * scale * Q_s_self,
            "wider: shallower flow,\nless transport", ha="center", va="bottom",
            fontsize=9, color=MUTED)
    ax.axvline(b_t, color=MUTED, lw=0.8, ls=(0, (1, 2)), zorder=1)
    ax.set_xlim(0, b[-1])
    ax.set_ylim(0, 1.3 * scale * Q_s.max())
    ax.set_xlabel("channel width $b$ (m)")
    ax.set_ylabel("sediment discharge $Q_s$ ($10^{-3}$ m$^3$/s)")
    ax.set_title("Gravel transport against channel width: $Q$ = %g m$^3$/s, "
                 "$S$ = %g, $D$ = %g m" % (Q, S, D), loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    out = os.path.join(HERE, "flux_vs_width.png")
    fig.savefig(out, dpi=150, facecolor="white")
    print()
    print("figure: %s" % out)


if __name__ == "__main__":
    main()
