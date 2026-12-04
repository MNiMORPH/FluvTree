"""
Results where discharge does not change are unchanged, to the bit: the same
runs with the sources before this work (a clean export of ff9aff5) and after
it, each writing its beds to a file, then compared.

    PYTHONPATH=<src> python unchanged_check.py run <out.npz>
    python unchanged_check.py compare <before.npz> <after.npz>

The runs give each head one boundary (as the test builders now do), so that the
sources before and after see the same network.
"""

import sys
import warnings

import numpy as np


def runs():
    from fluvtree.processes import build_network
    from fluvtree.solvers import FiniteVolumeSolver
    from fluvtree.solvers.diffusion import DiffusionSolver
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.closures.sand import SandClosure
    from fluvtree.hydraulics import CompoundChannelFlow

    YR = 3.15e7
    out = {}
    G = GravelClosure(D=0.03)
    SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    XT, XM = np.linspace(0.0, 19e3, 20), np.linspace(20e3, 39e3, 20)

    def y(S, Q0, Q1, B, **head):
        zm = S * (40e3 - XM)
        zt = zm[0] + S * (XM[0] - XT)
        return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                             z=[zt.copy(), zt.copy(), zm.copy()],
                             Q=[np.full(20, Q0), np.full(20, Q1), np.full(20, Q0 + Q1)],
                             B=[np.full(20, B)] * 3, x_bl=40e3, z_bl=0.0,
                             water_surface_bl="normal", **head)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # evolving channel, gravel confluence, slope heads, then a supply
        for name, head in (("ec_slope", dict(S0=0.005)), ("ec_supply", dict(Q_s_0=0.02))):
            net = y(0.005, 100.0, 60.0, 500.0, **head)
            s = EvolvingChannelSolver(net, G, Xi=0.1, k_w=4.88e-4)
            s.evolve(4, 20 * YR)
            out[name] = np.concatenate([s.z_t, s.z_f, s.b, s.h])
        # finite volume, gravel confluence, normal flow, then sand with backwater
        net = y(0.002, 50.0, 30.0, 300.0, S0=0.003)
        s = FiniteVolumeSolver(net, G)
        s.evolve(5, 50 * YR)
        out["fv_gravel"] = np.concatenate([net.get_segment_field(k, "z") for k in range(3)])
        x = np.linspace(0.0, 99e3, 100)
        net = build_network([[]], [[]], x=[x], z=[1e-4 * (100e3 - x)], Q=[np.full(100, 1000.0)],
                            B=[np.full(100, 3000.0)], x_bl=100e3, z_bl=0.0,
                            Q_s_0=1.5 * float(SAND.sediment_discharge(1000.0, 1e-4)))
        s = FiniteVolumeSolver(net, SAND, hydraulics=CompoundChannelFlow(3.0))
        s.evolve(5, 20 * YR)
        out["fv_sand_backwater"] = np.asarray(net.get_segment_field(0, "z")).copy()
        # diffusion, the GRLP form, a supply converted to the head slope
        net = y(0.002, 50.0, 30.0, 300.0, Q_s_0=0.01)
        s = DiffusionSolver(net, G)
        s.evolve(5, 50 * YR)
        out["diffusion"] = np.concatenate([net.get_segment_field(k, "z") for k in range(3)])
    return out


if __name__ == "__main__":
    if sys.argv[1] == "run":
        np.savez(sys.argv[2], **runs())
    else:
        a, b = np.load(sys.argv[2]), np.load(sys.argv[3])
        for k in sorted(a.files):
            same = np.array_equal(a[k], b[k])
            print("%-18s identical to the bit: %s   max |difference| %.3e   (%d values)"
                  % (k, same, np.max(np.abs(a[k] - b[k])), a[k].size))
