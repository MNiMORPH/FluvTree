"""Hash a short FiniteVolumeSolver run with no z_floor (BDF2 after the first step),
on a confluence network and on a single reach with a regime switch, so the code path
without rock can be shown bit-identical before and after the rock is added."""
import hashlib

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure

SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def y_network():
    up, down = [[], [], [0, 1]], [[2], [2], []]
    x = [np.arange(0, 20e3 + 1, 2e3), np.arange(0, 20e3 + 1, 2e3),
         np.arange(22e3, 60e3 + 1, 2e3)]
    z = [2e-4 * (62e3 - xi) for xi in x]
    Q = [np.full(xi.size, 300.0) for xi in x[:2]] + [np.full(x[2].size, 600.0)]
    B = [np.full(xi.size, 400.0) for xi in x[:2]] + [np.full(x[2].size, 900.0)]
    return build_network(up, down, x, z, Q, B, x_bl=62e3, z_bl=0.0, Q_s_0=0.02)


def reach():
    X = np.arange(0.0, 200e3 + 1.0, 2e3)
    B = np.where(X < 100e3, 1500.0, 20000.0)
    Q_s_0 = 3.0 * SAND.sediment_discharge_fixed_width(12000.0, 1.5e-4, 1500.0)
    return build_network([[]], [[]], [X], [1.5e-4 * (X[-1] + 2e3 - X)],
                         [np.full(X.size, 12000.0)], [B], x_bl=X[-1] + 2e3,
                         z_bl=0.0, Q_s_0=Q_s_0)


h = hashlib.sha256()
for build, confined in ((y_network, True), (y_network, False), (reach, True)):
    rn = build()
    s = FiniteVolumeSolver(rn, SAND, valley_confined=confined)
    for _ in range(4):
        s.evolve(nt=3, dt=3e9)
    for seg in rn.segment_ids:
        h.update(np.asarray(rn.get_segment_field(seg, "z")).tobytes())
        h.update(np.asarray(rn.get_segment_field(seg, "b")).tobytes())
print(h.hexdigest())
