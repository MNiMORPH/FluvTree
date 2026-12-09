"""Two checks beside order.py.

(a) Rock. The bare-rock reach of docs/analysis-door3/area_and_base_level.py (100
    nodes, dx = 150 m, the rock law K A**m S on drainage area A, K = 1e-14, m =
    0.45, H = 0.5 m, Q = 1e-7 A, no supply), base level falling as 2 mm/yr, and
    the uplift U(t) = 1 mm/yr (1 + sin(2 pi t / T)) over T = 1e12 s, step_control
    off, tol 1e-10 m. The coupler's way: z_bl set to its value at t + dt before
    each call of one step, and the uplift of t + dt passed to it. Error: max|z -
    z_ref| at T, z_ref the same at T / 1600. Also, with the uplift held at 1
    mm/yr, the coupler's z_bl against evolve(base_level=f).

(b) A jump. The sand reach of order.py (FiniteVolumeSolver) with a source that
    jumps from 0 to 1e-2 m/yr at T / 2, a step boundary at every dt: what keeping
    the history through a jump costs. Error against the same run at T / 2560.

Run with PYTHONPATH pointing at the code under test.
"""
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
import order

YR = order.YR
H, K, M = 0.5, 1e-14, 0.45
xr = 150.0 * np.arange(100)
A = 1e6 + 8.3e8 * (xr / xr[-1]) ** 2
zr0 = 1e-2 * (15e3 - xr) + 20.0 * np.sin(xr / 2e3)
TR = 1e12


def falling(t):
    return -2e-3 * t / YR


def uplift(t):
    return 1e-3 / YR * (1.0 + np.sin(2 * np.pi * t / TR))


def rock_run(nt, path="coupler", vary_uplift=True):
    rn = build_network([[]], [[]], [xr], [zr0.copy()], [1e-7 * A],
                       [np.full(100, 100.0)], x_bl=15e3, z_bl=0.0, Q_s_0=0.0)
    rn.set_segment_field(0, "A", A)
    rn.set_segment_field(0, "z_floor", zr0.copy())
    s = FiniteVolumeSolver(rn, order.SAND, floor_scale=H, rock_K=K, rock_m=M,
                           rock_discharge="A")
    dt = TR / nt
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in range(nt):
            t1 = (k + 1) * dt
            U = uplift(t1) if vary_uplift else 1e-3 / YR
            if path == "coupler":
                rn.set_z_bl(falling(t1))
                s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False, uplift=U)
            else:
                s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False, uplift=U,
                         base_level=falling)
    return np.asarray(rn.get_segment_field(0, "z"), float)


ref = rock_run(1600)
print("(a) rock: largest change of z over T %.3f m; |z_ref(T/800) - z_ref(T/1600)| "
      "%.2e m" % (np.max(np.abs(ref - zr0)), np.max(np.abs(rock_run(800) - ref))))
prev = None
for nt in (25, 50, 100):
    z = rock_run(nt)
    e = np.max(np.abs(z - ref))
    same = np.max(np.abs(rock_run(nt, vary_uplift=False)
                         - rock_run(nt, "function", vary_uplift=False)))
    print("  dt = T/%-3d  error %.4e m%s  uplift held: |coupler - base_level=f| %.1e m"
          % (nt, e, "" if prev is None else "  ratio %.2f  order %.2f"
             % (prev / e, np.log2(prev / e)), same))
    prev = e


def jump_run(nt):
    rn = order.reach()
    s = FiniteVolumeSolver(rn, order.SAND)
    dt = order.T / nt
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in range(nt):
            rn.set_source(1e-2 / YR if (k + 1) * dt > order.T / 2 else 0.0)
            s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False)
    return np.asarray(rn.get_segment_field(0, "z"), float)


ref = jump_run(2560)
print("(b) jump: largest change of z over T %.3f m; |z_ref(T/1280) - z_ref(T/2560)| "
      "%.2e m" % (np.max(np.abs(ref - order.z0)), np.max(np.abs(jump_run(1280) - ref))))
prev = None
for nt in (10, 20, 40, 80):
    e = np.max(np.abs(jump_run(nt) - ref))
    print("  dt = T/%-3d  error %.4e m%s" % (nt, e, "" if prev is None else
          "  ratio %.2f  order %.2f" % (prev / e, np.log2(prev / e))))
    prev = e
