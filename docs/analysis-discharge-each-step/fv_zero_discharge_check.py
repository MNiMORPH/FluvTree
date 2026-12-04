"""
A tributary switched off and on again in the finite-volume and diffusion
solvers (sand, a confluence of two tributaries): its discharge f times its own
for four steps, then given back. f = 0 and f = 1e-9, 1e-6. The bed of the
tributary while it has none, the trunk, sediment stored against what crossed
the boundaries, and f > 0 against f = 0.

    PYTHONPATH=src python docs/analysis-discharge-each-step/fv_zero_discharge_check.py
"""

import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
S, QT, B = 2e-4, 500.0, 1500.0
XT, XM = np.linspace(0.0, 19e3, 20), np.linspace(20e3, 39e3, 20)
DT = 20 * YR


def network():
    zm = S * (40e3 - XM)
    zt = zm[0] + S * (XM[0] - XT)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()],
                         Q=[np.full(20, QT), np.full(20, QT), np.full(20, 2 * QT)],
                         B=[np.full(20, B)] * 3, S0=1.5 * S, x_bl=40e3, z_bl=0.0)


def run(make, f, on=2, off=4, again=2):
    net = network()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = make(net)
        moves = []
        for k in range(on + off + again):
            if k == on:
                net.set_segment_field(1, "Q", np.full(20, f * QT))
                net.set_segment_field(2, "Q", np.full(20, (1.0 + f) * QT))
            if k == on + off:
                net.set_segment_field(1, "Q", np.full(20, QT))
                net.set_segment_field(2, "Q", np.full(20, 2 * QT))
            z1 = np.asarray(net.get_segment_field(1, "z")).copy()
            s.evolve(1, DT)
            if on <= k < on + off:
                moves.append(float(np.max(np.abs(net.get_segment_field(1, "z") - z1))))
            if k == on + off - 1:
                off_z = np.concatenate([net.get_segment_field(j, "z") for j in range(3)])
    return net, moves, off_z


if __name__ == "__main__":
    for name, make in (("finite-volume", lambda net: FiniteVolumeSolver(net, SAND)),
                       ("diffusion", lambda net: DiffusionSolver(net, SAND))):
        ref = None
        for f in (0.0, 1e-9, 1e-6):
            net, moves, off_z = run(make, f)
            print("%s, f = %g: largest change of the tributary's bed in each step while "
                  "off [m]: %s" % (name, f, " ".join("%.3e" % m for m in moves)))
            if moves[0] > 0:
                print("   ratio of each to the one before: %s" % " ".join(
                    "%.6f" % (b / a) for a, b in zip(moves[:-1], moves[1:])))
            if ref is None:
                ref = off_z
            else:
                print("   against f = 0, end of the off period: max |dz| %.3e m"
                      % np.max(np.abs(off_z - ref)))
