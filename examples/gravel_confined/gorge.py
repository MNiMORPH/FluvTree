"""
A gravel-bed river through a narrow reach.

One reach with constant water discharge, grain size and sediment supply. Its valley
is wide except for a gorge in the middle, which is narrower than the width the river
would form on its own. The reach runs to steady state twice:

- ``valley_confined=True`` (the default): the channel takes its self-formed width
  until that would exceed the valley width ``B``; in the gorge the flow is
  wall-bound, deeper, and carries the supply on a lower slope
  (:class:`fluvtree.solvers.FiniteVolumeSolver`);
- ``valley_confined=False``: the GRLP behavior, the self-formed channel everywhere,
  even where it is wider than its valley (:class:`fluvtree.solvers.DiffusionSolver`).
  FluvTree warns about this on purpose, and the warning is left to print.

Two checks on the steady state, each printed with its numbers: (1) the sediment flux
on every face equals the supply, and (2) the slope in the wall-bound reach is the
slope at which the fixed-width transport law of Wickert and Schildgen (2019),
Sect. 2.2, carries the supply at ``b = B``.

Run:  python gorge.py        (writes gorge.png next to this file)
"""

import os
import sys
import time

import numpy as np
from scipy.optimize import brentq

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))

from fluvtree.processes import build_network, GravelBed
from fluvtree.closures.gravel import GravelClosure

# --------------------------------------------------------------------------- #
# Parameters (all chosen for illustration; none is a measurement)
# --------------------------------------------------------------------------- #

YR = 3.15576e7              # seconds per year
Q = 100.0                   # water discharge [m^3/s], constant along the reach
D = 0.03                    # gravel grain size [m]
S_SUPPLY = 0.005            # slope at which the self-formed channel carries the supply [-]
S_INITIAL = 0.003           # uniform initial slope of both runs [-]
LENGTH = 100.0e3            # length of the reach [m]
DX = 1.0e3                  # node spacing [m]
B_WIDE = 500.0              # valley width outside the gorge [m]
B_GORGE = 40.0              # valley width in the gorge [m]
X_GORGE = (40.0e3, 60.0e3)  # the gorge: first and last node [m]
Z_BL = 0.0                  # base level: bed elevation one DX past the last node [m]
DT = 100.0 * YR             # time step [s]
NT_BLOCK = 10               # time steps between steady-state checks
STEADY_RATE = 1.0e-9        # steady when no node's bed changes faster than this [m/yr]
MAX_BLOCKS = 500            # stop here even if not steady (and say so)

CLOSURE = GravelClosure(D=D)
Q_S_0 = float(CLOSURE.sediment_discharge(Q, S_SUPPLY))   # sediment supply [m^3/s]

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED = "#0b0b0b", "#52514e"


def print_inputs(x, B):
    c = CLOSURE
    print("INPUTS")
    for name, value, what in (
            ("Q", "%g m^3/s" % Q, "water discharge, constant along the reach"),
            ("D", "%g m" % D, "gravel grain size"),
            ("S_SUPPLY", "%g" % S_SUPPLY,
             "slope at which the self-formed channel carries the supply"),
            ("Q_S_0", "%.6g m^3/s" % Q_S_0,
             "sediment supply at the head = GravelClosure.sediment_discharge"
             "(Q, S_SUPPLY)"),
            ("S_INITIAL", "%g" % S_INITIAL, "uniform initial slope of both runs"),
            ("LENGTH, DX", "%g km, %g km (%d nodes)" % (LENGTH / 1e3, DX / 1e3, x.size),
             "reach length and node spacing"),
            ("B_WIDE", "%g m" % B_WIDE, "valley width outside the gorge"),
            ("B_GORGE", "%g m" % B_GORGE, "valley width in the gorge"),
            ("X_GORGE", "%g to %g km (%d nodes)" % (
                X_GORGE[0] / 1e3, X_GORGE[1] / 1e3, int(np.sum(B == B_GORGE))),
             "first and last node of the gorge"),
            ("Z_BL", "%g m at x = %g km" % (Z_BL, (x[-1] + DX) / 1e3),
             "base level (bed elevation at the outlet)"),
            ("DT", "%g yr" % (DT / YR), "time step"),
            ("NT_BLOCK", "%d" % NT_BLOCK, "time steps between steady-state checks"),
            ("STEADY_RATE", "%g m/yr" % STEADY_RATE,
             "steady when max |bed change| / time over a block is below this"),
            ("MAX_BLOCKS", "%d" % MAX_BLOCKS, "cap on the number of blocks"),
            ("closure", "rho_s = %g, rho = %g kg/m^3, g = %g m/s^2, lambda_p = %g, "
             "epsilon = %g, tau*_c = %g, phi = %g" % (
                 c.rho_s, c.rho, c.g, c.lambda_p, c.epsilon, c.tau_star_c, c.phi),
             "GravelClosure defaults"),
            ("intermittency", "1", "the river is at Q all the time, so times are "
             "times of formative flow")):
        print("  %-13s = %-28s %s" % (name, value, what))
    print()
    print("DEFINITIONS")
    print("  face        the boundary between two neighboring nodes, and the one "
          "between the last node and base level")
    print("  S           channel slope on a face: bed drop across it / its length")
    print("  b           channel width on a face [m]; B: valley width on a face, the "
          "mean of its two nodes [m]")
    print("  wall-bound  a face on which b has reached B")
    print("  Q_s         sediment flux on a face [m^3/s]. Confined: "
          "FiniteVolumeSolver.face_state()['Q_s'].")
    print("              Unconfined: GravelClosure.sediment_discharge(Q, S) at the "
          "face slope.")
    print("  flux deviation   max over faces of |Q_s / Q_S_0 - 1|")
    print("  S_fixed_width    root in S of GravelClosure."
          "sediment_discharge_fixed_width(Q, S, B_GORGE) = Q_S_0 (scipy brentq)")
    print()


def make_network(x, B):
    x_bl = x[-1] + DX
    return build_network(
        [[]], [[]], x=[x.copy()], z=[Z_BL + S_INITIAL * (x_bl - x)],
        Q=[np.full(x.size, Q)], B=[B.copy()], S0=S_INITIAL, x_bl=x_bl, z_bl=Z_BL,
        Q_s_0=Q_S_0)


def run_to_steady(process, network, label):
    """Step in blocks until no node's bed changes faster than STEADY_RATE."""
    z_prev = network.get_segment_field(0, "z").copy()
    t0 = time.time()
    for block in range(1, MAX_BLOCKS + 1):
        process.step(dt=DT, nt=NT_BLOCK)
        z = network.get_segment_field(0, "z")
        rate = np.max(np.abs(z - z_prev)) / (NT_BLOCK * DT / YR)
        z_prev = z.copy()
        if rate < STEADY_RATE:
            break
    print("  %s: %s after %d blocks = %g yr; last max bed-change rate %.3g m/yr; "
          "%.2f s of computing" % (
              label, "steady" if rate < STEADY_RATE else "NOT STEADY (MAX_BLOCKS)",
              block, block * NT_BLOCK * DT / YR, rate, time.time() - t0))
    if rate == 0.0:
        print("    (a rate of exactly 0: the Newton solve took %d iterations on the "
              "last step, because every cell's\n     sediment imbalance was already "
              "below the solver's tolerance, tol = %g m of bed per step, the "
              "default)" % (process.solver.last_iterations, process._tol))
    return z.copy()


def face_slopes(x, z):
    """Slope on the face below every node (the last one reaches base level)."""
    return (z - np.r_[z[1:], Z_BL]) / DX


def main():
    x = np.arange(0.0, LENGTH + 1.0, DX)
    B = np.where((x >= X_GORGE[0]) & (x <= X_GORGE[1]), B_GORGE, B_WIDE)
    print_inputs(x, B)

    print("RUNS")
    rn_c = make_network(x, B)
    confined = GravelBed(rn_c, D=D, valley_confined=True,
                         hydraulic_radius=False)
    z_c = run_to_steady(confined, rn_c, "valley_confined=True ")
    rn_u = make_network(x, B)
    unconfined = GravelBed(rn_u, D=D, valley_confined=False)   # warns: intended
    z_u = run_to_steady(unconfined, rn_u, "valley_confined=False")
    print()

    # ---- the confined steady state, from the solver's own face state ----
    st = confined.solver.face_state()
    wb = st["wall_bound"]
    dev_c = np.max(np.abs(st["Q_s"] / Q_S_0 - 1.0))
    # ---- the unconfined steady state, from its bed ----
    S_u = face_slopes(x, z_u)
    b_u = CLOSURE.channel_width(Q, S_u)
    dev_u = np.max(np.abs(CLOSURE.sediment_discharge(Q, S_u) / Q_S_0 - 1.0))

    S_fixed = brentq(lambda S: float(CLOSURE.sediment_discharge_fixed_width(
        Q, S, B_GORGE)) - Q_S_0, 1e-6, 1e-1, xtol=1e-16, rtol=1e-14)
    b_self = float(CLOSURE.channel_width(Q, S_SUPPLY))

    print("RESULTS")
    print("  check 1, flux = supply on every face (%d faces per run):" % st["S"].size)
    print("    valley_confined=True : flux deviation %.3g" % dev_c)
    print("    valley_confined=False: flux deviation %.3g" % dev_u)
    print("  check 2, slope of the wall-bound reach (%d wall-bound faces, upstream "
          "nodes at x = %g to %g km):" % (
              wb.sum(), x[st["upstream_node"][wb]].min() / 1e3,
              x[st["upstream_node"][wb]].max() / 1e3))
    print("    modeled S on wall-bound faces: %.9f to %.9f" % (
        st["S"][wb].min(), st["S"][wb].max()))
    print("    S_fixed_width                : %.9f" % S_fixed)
    print("    max |S / S_fixed_width - 1|  : %.3g" % np.max(
        np.abs(st["S"][wb] / S_fixed - 1.0)))
    print("  self-formed faces of the confined run: S %.9f to %.9f (S_SUPPLY = %g), "
          "b %.2f to %.2f m" % (st["S"][~wb].min(), st["S"][~wb].max(), S_SUPPLY,
                                st["b"][~wb].min(), st["b"][~wb].max()))
    print("  self-formed width at S_SUPPLY: %.2f m (GravelClosure.channel_width); "
          "B_GORGE / that = %.3f" % (b_self, B_GORGE / b_self))
    print("  unconfined run: S %.9f to %.9f; its channel width %.2f to %.2f m, "
          "against B_GORGE = %g m" % (S_u.min(), S_u.max(), b_u.min(), b_u.max(),
                                      B_GORGE))
    print("  S_fixed_width / S_SUPPLY = %.4f" % (S_fixed / S_SUPPLY))
    h_w = float(CLOSURE.flow_depth_fixed_width(Q, S_fixed, B_GORGE))
    print("  flow depth: %.2f m wall-bound in the gorge "
          "(flow_depth_fixed_width(Q, S_fixed_width, B_GORGE)), %.2f m self-formed "
          "(channel_depth(S_SUPPLY))" % (h_w, float(CLOSURE.channel_depth(S_SUPPLY))))
    print("  Shields stress / tau*_c: %.3f wall-bound in the gorge, %.3f self-formed "
          "(1 + epsilon)" % (
              float(CLOSURE.shields_stress_fixed_width(Q, S_fixed, B_GORGE))
              / CLOSURE.tau_star_c, 1.0 + CLOSURE.epsilon))
    print("  bed elevation at the head (x = 0): confined %.2f m, unconfined %.2f m, "
          "difference %.2f m" % (z_c[0], z_u[0], z_u[0] - z_c[0]))

    # ---- figure ----
    xk = x / 1e3
    edges = np.r_[x, x[-1] + DX] / 1e3              # face i spans edges[i:i + 2]
    fig, axes = plt.subplots(3, 1, figsize=(8.0, 9.0), sharex=True)
    for ax in axes:
        ax.axvspan(X_GORGE[0] / 1e3, X_GORGE[1] / 1e3, color="#e9e8e4", lw=0,
                   zorder=0)
        ax.grid(color="#ededed", lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    ax = axes[0]
    ax.plot(xk, Z_BL + S_INITIAL * (x[-1] + DX - x), color=MUTED, lw=1.2,
            ls=(0, (1, 2)), label="initial bed, both runs")
    ax.plot(xk, z_u, color=ORANGE, lw=2, ls=(0, (5, 2)),
            label="valley_confined=False (GRLP)")
    ax.plot(xk, z_c, color=BLUE, lw=2, label="valley_confined=True")
    ax.set_ylabel("bed elevation (m)")
    ax.set_title("(a) long profiles at steady state", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    ax.text(0.5 * (X_GORGE[0] + X_GORGE[1]) / 1e3, 0.05, "gorge:\nwall-bound",
            transform=ax.get_xaxis_transform(), ha="center", va="bottom",
            fontsize=9, color=MUTED)

    ax = axes[1]
    ax.stairs(st["B_valley"], edges, baseline=None, color=INK, lw=1.5,
              label="valley width $B$")
    ax.stairs(b_u, edges, baseline=None, color=ORANGE, lw=2, ls=(0, (5, 2)),
              label="channel width $b$, valley_confined=False (GRLP)")
    ax.stairs(st["b"], edges, baseline=None, color=BLUE, lw=2,
              label="channel width $b$, valley_confined=True")
    ax.set_yscale("log")
    ax.set_ylim(20, 2.0e4)
    ax.set_ylabel("width (m)")
    ax.set_title("(b) channel width and valley width", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="upper left")

    ax = axes[2]
    ax.stairs(1e3 * S_u, edges, baseline=None, color=ORANGE, lw=2, ls=(0, (5, 2)),
              label="valley_confined=False (GRLP)")
    ax.stairs(1e3 * st["S"], edges, baseline=None, color=BLUE, lw=2,
              label="valley_confined=True")
    ax.plot(np.linspace(X_GORGE[0], X_GORGE[1], 6)[1:-1] / 1e3, [1e3 * S_fixed] * 4,
            color=INK, lw=0, marker="o", ms=6, mfc="none",
            label="fixed-width law at $b = B$, solved for the supply")
    ax.set_ylim(0, 1e3 * S_SUPPLY * 1.45)
    ax.set_ylabel("slope ($10^{-3}$)")
    ax.set_xlabel("distance downstream (km)")
    ax.set_title("(c) channel slope", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=9, loc="upper left")

    fig.tight_layout()
    out = os.path.join(HERE, "gorge.png")
    fig.savefig(out, dpi=150, facecolor="white")
    print()
    print("figure: %s" % out)


if __name__ == "__main__":
    main()
