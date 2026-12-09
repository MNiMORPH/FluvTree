"""
Bit-identity references for the rock-with-backwater work: short runs on every
path that is not (rock AND hydraulics). Prints a sha256 of each run's output
fields; the hashes taken at a07e2a9 / 13249f5 (before any change) are in NOTES.md.

Run from the worktree root:  PYTHONPATH=src python docs/analysis-rock-backwater/bit_identity.py
"""
import hashlib
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def y_net(Q_s_0):
    x = [1e3 * np.arange(6), 1e3 * np.arange(6), 1e3 * np.arange(6, 14)]
    z = [1e-3 * (14e3 - xi) for xi in x]
    return build_network([[], [], [0, 1]], [[2], [2], []], x, z,
                         [np.full(6, 300.0)] * 2 + [np.full(8, 600.0)],
                         [np.full(6, 400.0)] * 2 + [np.full(8, 800.0)],
                         x_bl=14e3, z_bl=0.0, Q_s_0=Q_s_0)


def digest(rn, names):
    h = hashlib.sha256()
    for name in names:
        for s in rn.segment_ids:
            h.update(np.ascontiguousarray(
                np.asarray(rn.get_segment_field(s, name), float)).tobytes())
    return h.hexdigest()[:16]


def neither():
    rn = y_net(0.05)
    FiniteVolumeSolver(rn, SAND).evolve(nt=4, dt=3e9)
    return digest(rn, ["z", "b"])


def rock_normal():
    rn = y_net(0.01)
    for s in rn.segment_ids:            # thin cover: part bare, part covered
        z = rn.get_segment_field(s, "z")
        rn.set_segment_field(s, "z_floor", z - 0.3)
    FiniteVolumeSolver(rn, SAND, floor_scale=0.5, rock_K=1e-9, rock_m=0.5).evolve(
        nt=4, dt=3e9, uplift=1e-3 / YR)
    return digest(rn, ["z", "z_floor", "b"])


def backwater():
    x = np.arange(0.0, 60e3 + 1.0, 2e3)
    x_bl = x[-1] + 2e3
    Q, S0, B = 12000.0, 1.5e-4, 1500.0
    rn = build_network([[]], [[]], x=[x], z=[S0 * (x_bl - x)],
                       Q=[np.full(x.size, Q)], B=[np.full(x.size, B)],
                       x_bl=x_bl, z_bl=0.0, Q_s_0=0.2)
    s = FiniteVolumeSolver(rn, SAND, hydraulics=GraduallyVariedFlow(25.0))
    s.evolve(nt=4, dt=3e8)
    return digest(rn, ["z", "h", "water_surface", "b"])


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    print("neither      ", neither())
    print("rock normal  ", rock_normal())
    print("backwater    ", backwater())
