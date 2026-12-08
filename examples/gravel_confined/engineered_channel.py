"""
A gravel-bed channel of engineered width that receives no gravel.

One reach with constant water discharge and grain size, and no sediment supply at
its head (the reach below a dam, for example). It starts at twice the threshold
slope and runs twice:

- with the segment field ``b_engineered`` set to a constant channel width. The bed
  lowers its slope until the Shields stress falls to the threshold of motion and then
  stops: the threshold slope of Wickert and Schildgen (2019), Eq. 42;
- left self-formed (no ``b_engineered``, same valley). A self-formed gravel-bed
  channel narrows as its slope falls, which holds its bed at ``(1 + epsilon)`` times
  the threshold of motion, so it never stops moving gravel: it keeps narrowing and
  flattening towards base level.

Both runs use ``valley_confined=True`` (:class:`fluvtree.solvers.FiniteVolumeSolver`)
and the same sequence of time steps.

Run:  python engineered_channel.py     (writes engineered_channel.png next to this file)
"""

import os
import sys
import time

import numpy as np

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
B_ENGINEERED = 60.0         # engineered channel width [m]
B_VALLEY = 500.0            # valley width [m], both runs
Q_S_0 = 0.0                 # sediment supply at the head [m^3/s]
INITIAL_OVER_THRESHOLD = 2.0    # initial slope / threshold slope
LENGTH = 100.0e3            # length of the reach [m]
DX = 1.0e3                  # node spacing [m]
Z_BL = 0.0                  # base level: bed elevation one DX past the last node [m]
DT_FIRST = 10.0 * YR        # first time step [s]
DT_GROWTH = 1.1             # each time step is this times the one before ...
DT_MAX = 1000.0 * YR        # ... up to this [s]
STEADY_RATE = 1.0e-8        # stopped when no node's bed changes faster than this [m/yr]
MAX_STEPS = 2000            # stop here even if still changing (and say so)
SNAPSHOT_YEARS = (0.0, 1.0e3, 1.0e4, 1.0e5)    # profiles drawn at the first step at
                                               # or after each of these, and at the end

CLOSURE = GravelClosure(D=D)
MID = int(round(0.5 * LENGTH / DX))             # the mid-reach node


def threshold_slope(closure, Q, b):
    """Slope at which the bed of a channel of width ``b`` is at the threshold of
    motion: Wickert and Schildgen (2019), Eq. 42, with the coefficient ``0.17**0.6``
    that :class:`GravelClosure` uses."""
    return (closure.tau_star_c * closure.R * closure.g ** 0.3 * closure.D ** 0.9
            * b ** 0.6 / (0.17 ** 0.6 * Q ** 0.6)) ** (10 / 7.0)


S_C = threshold_slope(CLOSURE, Q, B_ENGINEERED)
S_INITIAL = INITIAL_OVER_THRESHOLD * S_C


def print_inputs(x):
    c = CLOSURE
    print("INPUTS")
    for name, value, what in (
            ("Q", "%g m^3/s" % Q, "water discharge, constant along the reach"),
            ("D", "%g m" % D, "gravel grain size"),
            ("B_ENGINEERED", "%g m" % B_ENGINEERED,
             "engineered channel width (segment field b_engineered), first run only"),
            ("B_VALLEY", "%g m" % B_VALLEY, "valley width, both runs"),
            ("Q_S_0", "%g m^3/s" % Q_S_0, "sediment supply at the head"),
            ("S_c", "%.9f" % S_C, "threshold slope at b = B_ENGINEERED: "
             "(tau*_c R g^0.3 D^0.9 b^0.6 / (0.17^0.6 Q^0.6))^(10/7)"),
            ("S_INITIAL", "%.9f" % S_INITIAL,
             "uniform initial slope = INITIAL_OVER_THRESHOLD (%g) x S_c"
             % INITIAL_OVER_THRESHOLD),
            ("LENGTH, DX", "%g km, %g km (%d nodes)" % (LENGTH / 1e3, DX / 1e3, x.size),
             "reach length and node spacing"),
            ("Z_BL", "%g m at x = %g km" % (Z_BL, (x[-1] + DX) / 1e3),
             "base level (bed elevation at the outlet)"),
            ("DT_FIRST", "%g yr" % (DT_FIRST / YR), "first time step"),
            ("DT_GROWTH", "%g" % DT_GROWTH, "ratio of each time step to the one before"),
            ("DT_MAX", "%g yr" % (DT_MAX / YR), "largest time step"),
            ("STEADY_RATE", "%g m/yr" % STEADY_RATE,
             "the engineered run stops when max |bed change| / dt of a step is below this"),
            ("MAX_STEPS", "%d" % MAX_STEPS, "cap on the number of time steps"),
            ("closure", "rho_s = %g, rho = %g kg/m^3, g = %g m/s^2, lambda_p = %g, "
             "epsilon = %g, tau*_c = %g, phi = %g" % (
                 c.rho_s, c.rho, c.g, c.lambda_p, c.epsilon, c.tau_star_c, c.phi),
             "GravelClosure defaults"),
            ("intermittency", "1", "the river is at Q all the time, so times are "
             "times of formative flow")):
        print("  %-13s = %-28s %s" % (name, value, what))
    print()
    print("DEFINITIONS")
    print("  face       the boundary between two neighboring nodes, and the one "
          "between the last node and base level")
    print("  S          channel slope on a face (FiniteVolumeSolver.face_state()"
          "['S']); 'mid-reach' is the face below the node at x = %g km"
          % (x[MID] / 1e3))
    print("  b          channel width on a face (face_state()['b']) [m]")
    print("  Q_s        sediment flux on a face (face_state()['Q_s']) [m^3/s]")
    print("  tau*/tau*_c   GravelClosure.shields_stress_fixed_width(Q, S, b) / "
          "tau*_c on a face")
    print("  self-formed run: the same reach with no b_engineered, on the same "
          "time steps as the engineered run")
    print()


def make_network(x, engineered):
    x_bl = x[-1] + DX
    rn = build_network(
        [[]], [[]], x=[x.copy()], z=[Z_BL + S_INITIAL * (x_bl - x)],
        Q=[np.full(x.size, Q)], B=[np.full(x.size, B_VALLEY)], S0=S_INITIAL,
        x_bl=x_bl, z_bl=Z_BL, Q_s_0=Q_S_0)
    if engineered:
        rn.set_segment_field(0, "b_engineered", np.full(x.size, B_ENGINEERED))
    return rn


def run(x, engineered, dts=None):
    """Run one reach. With ``dts=None`` the time steps grow from DT_FIRST and the run
    ends when the bed stops changing (STEADY_RATE); otherwise the given steps are
    taken. Returns the history: times [s], bed profiles, and face states."""
    rn = make_network(x, engineered)
    process = GravelBed(rn, D=D, valley_confined=True,
                        hydraulic_radius=False)
    hist = dict(t=[0.0], z=[rn.get_segment_field(0, "z").copy()],
                S_mid=[S_INITIAL], S_min=[S_INITIAL], S_max=[S_INITIAL],
                b_mid=[float(process.solver.face_state()["b"][MID])], dt=[])
    t0 = time.time()
    dt, stopped = DT_FIRST, False
    for step in range(MAX_STEPS if dts is None else len(dts)):
        if dts is not None:
            dt = dts[step]
        process.step(dt=dt, nt=1)
        z = rn.get_segment_field(0, "z").copy()
        st = process.solver.face_state()
        rate = np.max(np.abs(z - hist["z"][-1])) / (dt / YR)
        hist["t"].append(hist["t"][-1] + dt)
        hist["z"].append(z)
        hist["dt"].append(dt)
        hist["S_mid"].append(float(st["S"][MID]))
        hist["S_min"].append(float(st["S"].min()))
        hist["S_max"].append(float(st["S"].max()))
        hist["b_mid"].append(float(st["b"][MID]))
        if dts is None and rate < STEADY_RATE:
            stopped = True
            break
        dt = min(dt * DT_GROWTH, DT_MAX)
    label = "engineered " if engineered else "self-formed"
    if dts is None:
        end = ("stopped changing" if stopped
               else "STILL CHANGING at MAX_STEPS")
    else:
        end = "same time steps"
    print("  %s: %s, %d steps, %.6g yr; max bed-change rate on the last step "
          "%.3g m/yr; %.2f s of computing" % (
              label, end, len(hist["dt"]), hist["t"][-1] / YR, rate,
              time.time() - t0))
    for key in ("t", "S_mid", "S_min", "S_max", "b_mid"):
        hist[key] = np.array(hist[key])
    hist["state"] = st
    return hist


def snapshot_indices(t):
    idx = [int(np.searchsorted(t / YR, year)) for year in SNAPSHOT_YEARS
           if year < t[-1] / YR]
    return idx + [len(t) - 1]


def year_label(years):
    return "start" if years == 0 else "{:,.0f} yr".format(years)


def main():
    x = np.arange(0.0, LENGTH + 1.0, DX)
    print_inputs(x)

    print("RUNS")
    eng = run(x, engineered=True)
    free = run(x, engineered=False, dts=eng["dt"])
    print()

    st = eng["state"]
    tau = CLOSURE.shields_stress_fixed_width(Q, st["S"], st["b"]) / CLOSURE.tau_star_c
    Q_s_initial = float(CLOSURE.sediment_discharge_fixed_width(
        Q, S_INITIAL, B_ENGINEERED))
    sf = free["state"]
    print("RESULTS at t = %.6g yr" % (eng["t"][-1] / YR))
    print("  engineered channel (b = %g m on every face: %s)" % (
        B_ENGINEERED, bool(np.all(st["b"] == B_ENGINEERED))))
    print("    final S over all faces  : %.9f to %.9f" % (st["S"].min(), st["S"].max()))
    print("    threshold slope S_c     : %.9f" % S_C)
    print("    final S / S_c           : %.6f to %.6f" % (
        st["S"].min() / S_C, st["S"].max() / S_C))
    print("    lowest S / S_c on any face at any step: %.6f" % (
        eng["S_min"].min() / S_C))
    print("    final tau*/tau*_c       : %.6f to %.6f" % (tau.min(), tau.max()))
    print("    final Q_s, largest on any face: %.3g m^3/s (%.3g of the %.4g m^3/s "
          "the channel carried at the initial slope)" % (
              st["Q_s"].max(), st["Q_s"].max() / Q_s_initial, Q_s_initial))
    print("    bed elevation at the head: %.2f m at the start, %.2f m at the end"
          % (eng["z"][0][0], eng["z"][-1][0]))
    print("  self-formed channel")
    print("    final S over all faces  : %.3g to %.3g  (S / S_c: %.3g to %.3g)" % (
        sf["S"].min(), sf["S"].max(), sf["S"].min() / S_C, sf["S"].max() / S_C))
    print("    channel width b at mid-reach: %.2f m at the start, %.3g m at the end"
          % (free["b_mid"][0], free["b_mid"][-1]))
    print("    final Q_s, largest on any face: %.3g m^3/s" % sf["Q_s"].max())
    print("    bed elevation at the head: %.2f m at the start, %.3g m at the end"
          % (free["z"][0][0], free["z"][-1][0]))
    print("    lowest bed elevation of any node at any step: %.3g m (base level "
          "%g m)" % (min(z.min() for z in free["z"]), Z_BL))

    # ---- figure ----
    xk = x / 1e3
    snaps = snapshot_indices(eng["t"])
    blues = plt.get_cmap("Blues")(np.linspace(0.35, 1.0, len(snaps)))
    BLUE, ORANGE, INK, MUTED = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e"

    fig = plt.figure(figsize=(8.0, 8.0))
    gs = fig.add_gridspec(2, 2, height_ratios=(1.0, 1.0))
    ax_e = fig.add_subplot(gs[0, 0])
    ax_f = fig.add_subplot(gs[0, 1], sharey=ax_e)
    ax_s = fig.add_subplot(gs[1, :])
    for ax in (ax_e, ax_f, ax_s):
        ax.grid(color="#ededed", lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    for ax, hist in ((ax_e, eng), (ax_f, free)):
        for i, color in zip(snaps, blues):
            ax.plot(xk, hist["z"][i], color=color, lw=1.8,
                    label=year_label(hist["t"][i] / YR))
        ax.set_xlabel("distance downstream (km)")
    ax_e.plot(xk, Z_BL + S_C * (x[-1] + DX - x), color=INK, lw=1.2, ls=(0, (1, 2)),
              label="threshold slope, Eq. 42")
    ax_e.set_ylabel("bed elevation (m)")
    ax_e.set_title("(a) engineered width, $b$ = %g m" % B_ENGINEERED, loc="left",
                   fontsize=11)
    ax_f.set_title("(b) self-formed width", loc="left", fontsize=11)
    ax_f.tick_params(labelleft=False)
    ax_e.legend(frameon=False, fontsize=9, loc="upper right", title="bed at")
    ax_f.legend(frameon=False, fontsize=9, loc="upper right", title="bed at")

    t_yr = eng["t"][1:] / YR
    ax_s.plot(t_yr, free["S_mid"][1:] / S_C, color=ORANGE, lw=2, ls=(0, (5, 2)),
              label="self-formed width")
    ax_s.plot(t_yr, eng["S_mid"][1:] / S_C, color=BLUE, lw=2,
              label="engineered width, $b$ = %g m" % B_ENGINEERED)
    ax_s.axhline(1.0, color=INK, lw=1.2, ls=(0, (1, 2)),
                 label="threshold slope, Eq. 42: $S_c$ = %.5f" % S_C)
    ax_s.set_xscale("log")
    ax_s.set_yscale("log")
    ax_s.set_xlabel("time (yr of formative flow)")
    ax_s.set_ylabel("mid-reach slope / threshold slope")
    ax_s.set_title("(c) slope at mid-reach (x = %g km)" % (x[MID] / 1e3), loc="left",
                   fontsize=11)
    ax_s.legend(frameon=False, fontsize=9, loc="lower left")

    fig.tight_layout()
    out = os.path.join(HERE, "engineered_channel.png")
    fig.savefig(out, dpi=150, facecolor="white")
    print()
    print("figure: %s" % out)


if __name__ == "__main__":
    main()
