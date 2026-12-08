"""
Mobile-bed runs of the evolving channel, to compare the sources before and
after a change that must be the same for Q > 0 up to rounding: each run writes
its thalweg, floodplain, width and depth to a file; ``compare`` prints the
largest relative change of each (|a - b| / max|a|, by run and field).

    PYTHONPATH=<src> python sample_runs.py run <out.npz>
    python sample_runs.py compare <before.npz> <after.npz>

Runs (gravel confluence, two tributaries 20 km into a trunk 20 km; steps of
20 yr): defaults; the fitted friction weight; the fitted weight with
junction="level"; a sand reach under a water level given at base level, with
the fitted weight; and the gravel confluence with the fitted weight whose
tributary 1 has no discharge for two steps after two with it.
"""

import sys
import warnings

import numpy as np


def runs():
    from fluvtree.processes import build_network
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.closures.sand import SandClosure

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

    def keep(name, s):
        out[name] = np.stack([s.z_t, s.z_f, s.b, s.h])

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name, kw in (("ec_default", {}), ("ec_fit", dict(friction_fit=10.0 / 3.0)),
                         ("ec_fit_level", dict(friction_fit=10.0 / 3.0, junction="level"))):
            net = y(0.005, 100.0, 60.0, 500.0, S0=0.005)
            s = EvolvingChannelSolver(net, G, Xi=0.1, k_w=4.88e-4, **kw)
            s.evolve(4, 20 * YR)
            keep(name, s)
        x = np.linspace(0.0, 49e3, 50)
        net = build_network([[]], [[]], x=[x], z=[1e-4 * (50e3 - x)], Q=[np.full(50, 1000.0)],
                            B=[np.full(50, 3000.0)], x_bl=50e3, z_bl=0.0,
                            Q_s_0=1.5 * float(SAND.sediment_discharge(1000.0, 1e-4)))
        s = EvolvingChannelSolver(net, SAND, Xi=0.1, k_w=1e-4, water_level=4.0,
                                  friction_fit=10.0 / 3.0)
        s.evolve(4, 20 * YR)
        keep("ec_sand_level_fit", s)
        net = y(0.005, 100.0, 60.0, 500.0, S0=0.005)
        s = EvolvingChannelSolver(net, G, Xi=0.1, k_w=4.88e-4, friction_fit=10.0 / 3.0)
        s.evolve(2, 20 * YR)
        net.set_segment_field(1, "Q", np.zeros(20))
        net.set_segment_field(2, "Q", np.full(20, 100.0))
        s.evolve(2, 20 * YR)
        keep("ec_fit_dry_tributary", s)
    return out


if __name__ == "__main__":
    if sys.argv[1] == "run":
        np.savez(sys.argv[2], **runs())
    else:
        a, b = np.load(sys.argv[2]), np.load(sys.argv[3])
        names = ("thalweg", "floodplain", "width", "depth")
        worst = 0.0
        for k in sorted(a.files):
            rel = [np.max(np.abs(a[k][i] - b[k][i])) / np.max(np.abs(a[k][i])) for i in range(4)]
            worst = max(worst, max(rel))
            print("%-22s identical: %-5s  " % (k, np.array_equal(a[k], b[k]))
                  + "  ".join("%s %.2e" % (n, r) for n, r in zip(names, rel)))
        print("largest relative change over all runs and fields: %.2e" % worst)
