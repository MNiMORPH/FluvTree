"""Step 2 (2): h >= 0 under BDF2.

One reach of 20 nodes (dx = 1 km, Q = 300 m^3/s, B = 400 m, slope 1e-3) with a
uniform alluvium h0 on a fixed rock floor (K = 0), no supply at the head, H = 0.5 m:
the alluvium is stripped to the rock. Eight steps of dt, the first backward Euler,
then BDF2, step_control off, tol 1e-10 m. Reported per (h0, dt): the thinnest
alluvium after each step, and the number of non-convergence warnings."""
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from common import SAND

H = 0.5
dx, nx = 1e3, 20
x = dx * np.arange(nx)
x_bl = dx * nx
z0 = 1e-3 * (x_bl - x)
print("h0 [m]  dt [s]   min h after each step [m]  (warnings)")
for h0 in (1.0, 2.0, 3.0):
    for dt in (1e9, 3e9, 1e10, 3e10):
        rn = build_network([[]], [[]], [x], [z0.copy()], [np.full(nx, 300.0)],
                           [np.full(nx, 400.0)], x_bl=x_bl, z_bl=0.0, Q_s_0=0.0)
        rn.set_segment_field(0, "z_floor", z0 - h0)
        s = FiniteVolumeSolver(rn, SAND, floor_scale=H)
        mins = []
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            for _ in range(8):
                s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False)
                h = rn.get_segment_field(0, "z") - rn.get_segment_field(0, "z_floor")
                mins.append(h.min())
        print("%.0f  %.0e  %s  (%d)" % (h0, dt, " ".join("%.2e" % m for m in mins),
                                       len(w)))
