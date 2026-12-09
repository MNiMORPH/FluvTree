"""Step 2 (4, coordinator's additions): the rock law's own discharge, and base
level in time.

The reach of tests/test_rock_under_alluvium.py::_area_reach: 100 nodes, dx = 150 m,
drainage area A from 1e6 to 8.3e8 m^2, bare rock, slope 1e-2 with 20 m undulations,
no supply, K = 1e-14 (per s),
m = 0.45, H = 0.5 m, base level falling 2 mm/yr; 100 steps of 1e10 s, tol 1e-10 m,
step_control off.

(a) Newton with A in the closure's place (Q = A, the rock law on Q), and with the
    closure on Q = 1e-7 A and the rock law on the field A (rock_discharge="A"):
    warnings and iterations.
(b) Base level in time: z_bl set on the network between calls (which restarts
    BDF2, so every step is backward Euler) against evolve(base_level=f): the
    largest |z - z_ref| at the end, z_ref the same run at dt / 64 with base_level.
"""
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from common import SAND, YR

H, K, M = 0.5, 1e-14, 0.45
x = 150.0 * np.arange(100)
A = 1e6 + 8.3e8 * (x / x[-1]) ** 2
z0 = 1e-2 * (15e3 - x) + 20.0 * np.sin(x / 2e3)


def falling(t):
    return -2e-3 * t / YR


def run(q_scale, field, dt, nt, between_calls=False):
    rn = build_network([[]], [[]], [x], [z0.copy()], [q_scale * A],
                       [np.full(100, 100.0)], x_bl=15e3, z_bl=0.0, Q_s_0=0.0)
    rn.set_segment_field(0, "A", A)
    rn.set_segment_field(0, "z_floor", z0.copy())
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=K, rock_m=M,
                           rock_discharge=field)
    iters = []
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        for k in range(nt):
            if between_calls:
                rn.set_z_bl(falling((k + 1) * dt))
                s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False)
            else:
                s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False,
                         base_level=falling)
            iters.append(s.last_iterations)
    nw = sum(issubclass(wi.category, RuntimeWarning) for wi in w)
    return np.asarray(rn.get_segment_field(0, "z")), nw, iters


T = 1e12
for label, q, field in (("Q = A, rock law on Q          ", 1.0, "Q"),
                        ("Q = 1e-7 A, rock law on A     ", 1e-7, "A")):
    z, nw, it = run(q, field, T / 100, 100)
    print("(a) %s non-convergence warnings %3d; Newton iterations max %d, mean %.2f"
          % (label, nw, max(it), np.mean(it)))
z_ref = run(1e-7, "A", T / 6400, 6400)[0]
for nt in (25, 50, 100):
    be = run(1e-7, "A", T / nt, nt, between_calls=True)[0]
    bd = run(1e-7, "A", T / nt, nt)[0]
    print("(b) dt = %.0e s: max|z - z_ref|  z_bl between calls (Euler) %.3e m,"
          "  base_level (BDF2) %.3e m" % (T / nt, np.max(np.abs(be - z_ref)),
                                          np.max(np.abs(bd - z_ref))))
print("    largest change of z over T: %.3f m" % np.max(np.abs(z_ref - z0)))
