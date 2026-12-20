"""
Each width_mode against the backwater solver on a uniform reach whose outlet is at
normal depth.

Three runs per case, all SandBed with hydraulic_radius=False (the depth, as the
width modes and the backwater section both use):
  DS   width_mode="capped" or "valley", normal flow: DiffusionSolver, Picard
       (tol 1e-9 m)
  FV   no width_mode, normal flow: FiniteVolumeSolver, Newton; for "valley" the
       network carries b_engineered = B
  BW   no width_mode, backwater=True, water_level="normal": FiniteVolumeSolver
       with GraduallyVariedFlow; for "valley" b_engineered = B as in FV

Part 1 (steady), 200-km reach, dx = 2 km, initial slope 1e-4, supply for a slope
of 1.5e-4: the channel width and sediment flux each run takes on the initial,
uniform bed (the width rule, before any evolution); max |z_DS - z_BW| and
max |z_FV - z_BW| [m] after 10 and after 400 steps of 3e11 s; the final slope
against 1.5e-4.

Part 2 (transient): the same reach after 10 steps of 3e8 s, at dx = 2 km and
500 m: the bed is not uniform while it adjusts, so the backwater flow is not
normal flow there; this shows how large that difference is and whether it falls
with dx.

Run: OMP_NUM_THREADS=1 PYTHONPATH=src python docs/analysis-backwater-width-mode/compare_at_normal_depth.py
"""
import warnings

import numpy as np

from fluvtree.processes import SandBed, build_network
from fluvtree.closures.sand import SandClosure

D, N, TAU = 0.5e-3, 0.035, 6.0
C = SandClosure(D=D, n=N, tau_crit_bank=TAU)
Q = 12000.0
LENGTH = 200e3
S_TARGET, S_INIT = 1.5e-4, 1.0e-4


def grid(dx):
    x = np.arange(0.0, LENGTH + 1.0, dx)
    return x, x[-1] + dx


def network(B, Q_s_0, engineered, dx):
    x, x_bl = grid(dx)
    rn = build_network([[]], [[]], x=[x], z=[S_INIT * (x_bl - x)],
                       Q=[np.full(x.size, Q)], B=[np.full(x.size, B)],
                       x_bl=x_bl, z_bl=0.0, Q_s_0=Q_s_0)
    if engineered:
        rn.set_segment_field(0, "b_engineered", np.full(x.size, B))
    return rn


def build(mode, B, Q_s_0, kind, dx):
    kw = dict(D=D, n=N, tau_crit_bank=TAU, hydraulic_radius=False)
    if kind == "DS":
        rn = network(B, Q_s_0, False, dx)
        return rn, SandBed(rn, width_mode=mode, tol=1e-9, **kw)
    rn = network(B, Q_s_0, mode == "valley", dx)
    if kind == "FV":
        return rn, SandBed(rn, **kw)
    return rn, SandBed(rn, backwater=True, water_level="normal", **kw)


def initial_width_and_flux(p, kind):
    s = p.solver
    if kind == "BW":
        z = np.concatenate(s._pull_z())
        eq = s.hydraulics.solve(z, s._valley_width(z))[1]
        return eq["b"], eq["Q_s"]
    st = s.face_state()
    return st["b"], st["Q_s"]


CASES = [
    ("capped", 1500.0, float(C.sediment_discharge_fixed_width(Q, S_TARGET, 1500.0)),
     "wall-bound (B = 1500 m)"),
    ("capped", 1.0e6, float(C.sediment_discharge(Q, S_TARGET)),
     "self-formed (B = 1e6 m)"),
    ("valley", 1500.0, float(C.sediment_discharge_fixed_width(Q, S_TARGET, 1500.0)),
     "valley fill (B = 1500 m)"),
    ("valley", 3000.0, float(C.sediment_discharge_fixed_width(Q, S_TARGET, 3000.0)),
     "valley fill (B = 3000 m, wider than the self-formed channel)"),
]


def steady():
    print("PART 1: steady state, dx = 2 km, steps of 3e11 s")
    x, x_bl = grid(2e3)
    for mode, B, Q_s_0, label in CASES:
        print("\nwidth_mode=%r, %s, Q_s_0 = %.6g m3/s" % (mode, label, Q_s_0))
        z10, z400 = {}, {}
        for k in ("DS", "FV", "BW"):
            rn, p = build(mode, B, Q_s_0, k, 2e3)
            b0, Qs0 = initial_width_and_flux(p, k)
            print("  %s initial bed: b %.6f..%.6f m, Q_s %.9g..%.9g m3/s"
                  % (k, np.nanmin(b0), np.nanmax(b0), np.nanmin(Qs0[1:]),
                     np.nanmax(Qs0[1:])))
            p.step(3e11, nt=10)
            z10[k] = rn.get_segment_field(0, "z").copy()
            p.step(3e11, nt=390)
            z400[k] = rn.get_segment_field(0, "z").copy()
        for k in ("DS", "FV"):
            print("  max|z_%s - z_BW|: after 10 steps %.3e m, after 400 %.3e m"
                  % (k, np.max(np.abs(z10[k] - z10["BW"])),
                     np.max(np.abs(z400[k] - z400["BW"]))))
        print("  max|z_DS - z_FV| after 400 steps: %.3e m"
              % np.max(np.abs(z400["DS"] - z400["FV"])))
        print("  bed change over the run (BW): %.3f m"
              % np.max(np.abs(z400["BW"] - S_INIT * (x_bl - x))))
        for k in ("DS", "FV", "BW"):
            S = -np.diff(z400[k]) / np.diff(x)
            print("  %s final slope / 1.5e-4 - 1: %.3e .. %.3e"
                  % (k, S.min() / S_TARGET - 1, S.max() / S_TARGET - 1))


def transient():
    print("\nPART 2: transient, 10 steps of 3e8 s")
    for mode, B, Q_s_0, label in CASES:
        print("\nwidth_mode=%r, %s" % (mode, label))
        for dx in (2e3, 500.0):
            x, x_bl = grid(dx)
            z = {}
            for k in ("DS", "FV", "BW"):
                rn, p = build(mode, B, Q_s_0, k, dx)
                p.step(3e8, nt=10)
                z[k] = rn.get_segment_field(0, "z").copy()
            print("  dx %5.0f m: bed change %.3f m; max|z_DS - z_FV| %.3e, "
                  "max|z_FV - z_BW| %.3e, max|z_DS - z_BW| %.3e m"
                  % (dx, np.max(np.abs(z["BW"] - S_INIT * (x_bl - x))),
                     np.max(np.abs(z["DS"] - z["FV"])),
                     np.max(np.abs(z["FV"] - z["BW"])),
                     np.max(np.abs(z["DS"] - z["BW"]))))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    print("self-formed width at Q = %g m3/s, S = 1.5e-4: %.1f m"
          % (Q, C.channel_width(Q, S_TARGET)))
    steady()
    transient()
