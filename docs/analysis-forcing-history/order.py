"""Order of accuracy under forcing set between calls, as a coupler (the BMI's
set_value) sets it.

A sand reach on the FiniteVolumeSolver, normal flow, step_control off: 40 nodes,
dx = 500 m, bed slope 1.5e-4, Q = 300 m3/s, B = 1500 m, a head supply Q_s_0 =
0.0144312 m3/s (the closure's flux at that slope: the reach starts in
equilibrium), base level at 0 m. The reach's diffusive time, L^2 / D, is about
50 yr. Over T = 100 yr one forcing
varies smoothly in time; before every call of evolve(nt=1, dt) it is set on the
network at its value at the end of that step, t + dt (the coupler's way):

  base level  z_bl(t) = -2 t/T - 1.5 sin(2 pi t / T)  [m]
  discharge   Q(t)    = 300 (1 + 0.5 sin(2 pi t / T)) [m3/s], every node
  source      s(t)    = 1e-2 sin(2 pi t / T)          [m/yr], every node
  all         the three together

The error is max|z - z_ref| at T, z_ref the same run (this code) at T / 2560.
"order" is log2 of the ratio of errors at successive halvings. For base level,
also the largest |z_coupler - z_base_level=f| (the existing evolve(base_level=f)
path) at each dt.

Run with PYTHONPATH pointing at the code under test (src before or after).
An argument "diffusion" runs the DiffusionSolver (tol 1e-10, Picard) in place of
the FiniteVolumeSolver (no base_level=f there).
"""
import sys
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import DiffusionSolver, FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
T = 100 * YR
N = 40
x = 500.0 * np.arange(N)
X_BL = 500.0 * N
z0 = 1.5e-4 * (X_BL - x)


def zbl(t):
    return -2.0 * t / T - 1.5 * np.sin(2 * np.pi * t / T)


def Q(t):
    return 300.0 * (1.0 + 0.5 * np.sin(2 * np.pi * t / T))


def src(t):
    return 1e-2 / YR * np.sin(2 * np.pi * t / T)


def reach():
    return build_network([[]], [[]], [x], [z0.copy()], [np.full(N, 300.0)],
                         [np.full(N, 1500.0)], x_bl=X_BL, z_bl=0.0,
                         Q_s_0=0.014431227959882931)


DIFFUSION = sys.argv[1:] == ["diffusion"]


def run(case, nt, path="coupler"):
    rn = reach()
    s = (DiffusionSolver if DIFFUSION else FiniteVolumeSolver)(rn, SAND)
    dt = T / nt
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in range(nt):
            t1 = (k + 1) * dt
            if case in ("discharge", "all"):
                rn.set_segment_field(0, "Q", np.full(N, Q(t1)))
            if case in ("source", "all"):
                rn.set_source(src(t1))
            if case in ("base level", "all") and path == "coupler":
                rn.set_z_bl(zbl(t1))
            if DIFFUSION:
                s.evolve(nt=1, dt=dt, tol=1e-10)
            else:
                s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False,
                         base_level=zbl if path == "function" else None)
    return np.asarray(rn.get_segment_field(0, "z"), float)


NREF = 2560
STEPS = (10, 20, 40, 80)


def main():
    for case in ("base level", "discharge", "source", "all"):
        ref = run(case, NREF)
        ref2 = run(case, NREF // 2)
        print("%s: largest change of z over T %.3f m; |z_ref(T/%d) - z_ref(T/%d)| %.2e m"
              % (case, np.max(np.abs(ref - z0)), NREF // 2, NREF,
                 np.max(np.abs(ref2 - ref))))
        prev = None
        for nt in STEPS:
            z = run(case, nt)
            e = np.max(np.abs(z - ref))
            line = "  dt = T/%-3d  error %.4e m" % (nt, e)
            if prev is not None:
                line += "  ratio %.2f  order %.2f" % (prev / e, np.log2(prev / e))
            if case == "base level" and not DIFFUSION:
                zf = run(case, nt, path="function")
                line += "  |coupler - base_level=f| %.1e m" % np.max(np.abs(z - zf))
            print(line)
            prev = e
        sys.stdout.flush()


if __name__ == "__main__":
    main()
