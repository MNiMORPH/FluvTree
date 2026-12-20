"""
Bit-identity references for base level in time with backwater: short runs on
every path that the change must leave as it was (``base_level=None`` with
backwater, with and without rock; ``base_level`` under normal flow, with and
without rock). Prints a sha256 of each run's output fields; the hashes taken at
b1d4be3 (before any change) are in NOTES.md.

Run from the worktree root:
    PYTHONPATH=src python docs/analysis-backwater-base-level/bit_identity.py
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


def reach(rock=False):
    x = 1e3 * np.arange(30)
    z = 1e-3 * (30e3 - x)
    rn = build_network([[]], [[]], [x], [z.copy()], [np.full(x.size, 300.0)],
                       [np.full(x.size, 400.0)], x_bl=30e3, z_bl=0.0, Q_s_0=0.02)
    if rock:
        rn.set_segment_field(0, "z_floor", z - 0.3)
    return rn


def digest(rn, names):
    h = hashlib.sha256()
    for name in names:
        for s in rn.segment_ids:
            h.update(np.ascontiguousarray(
                np.asarray(rn.get_segment_field(s, name), float)).tobytes())
    return h.hexdigest()[:16]


def _falling(t):
    return -1e-3 * t / YR


ROCK = dict(floor_scale=0.5, rock_K=1e-9, rock_m=0.5)


def backwater(level, rock):
    rn = reach(rock)
    s = FiniteVolumeSolver(rn, SAND, hydraulics=GraduallyVariedFlow(level),
                           **(ROCK if rock else {}))
    s.evolve(nt=4, dt=3e8)
    return digest(rn, ["z", "h", "water_surface", "b"]
                  + (["z_floor"] if rock else []))


def normal_flow_base_level(rock):
    rn = reach(rock)
    s = FiniteVolumeSolver(rn, SAND, **(ROCK if rock else {}))
    s.evolve(nt=4, dt=3e8, base_level=_falling)
    return digest(rn, ["z", "b"] + (["z_floor"] if rock else []))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    print("backwater, level 3 m            ", backwater(3.0, False))
    print("backwater, normal outlet        ", backwater("normal", False))
    print("rock + backwater, level 3 m     ", backwater(3.0, True))
    print("rock + backwater, normal outlet ", backwater("normal", True))
    print("normal flow, base_level         ", normal_flow_base_level(False))
    print("rock, normal flow, base_level   ", normal_flow_base_level(True))
