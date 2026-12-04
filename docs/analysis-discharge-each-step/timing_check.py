"""The cost of reading the network before every step: the same runs, one step
per call of evolve (the scheduler's way), with the sources before this work
and after it. Best of three, wall time.

    PYTHONPATH=<src> python timing_check.py
"""
import time
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
G = GravelClosure(D=0.03)


def y(n, S, Q0, Q1, B, S0):
    XT, XM = np.linspace(0.0, (n - 1) * 1e3, n), np.linspace(n * 1e3, (2 * n - 1) * 1e3, n)
    zm = S * (2 * n * 1e3 - XM)
    zt = zm[0] + S * (XM[0] - XT)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT, XT.copy(), XM],
                         z=[zt.copy(), zt.copy(), zm.copy()],
                         Q=[np.full(n, Q0), np.full(n, Q1), np.full(n, Q0 + Q1)],
                         B=[np.full(n, B)] * 3, S0=S0, x_bl=2 * n * 1e3, z_bl=0.0,
                         water_surface_bl="normal")


def best(f, k=3):
    t = []
    for _ in range(k):
        t0 = time.perf_counter()
        f()
        t.append(time.perf_counter() - t0)
    return min(t)


def fv():
    s = FiniteVolumeSolver(y(200, 0.002, 50.0, 30.0, 300.0, 0.003), G)
    for _ in range(200):
        s.evolve(1, 10 * YR)


def diff():
    s = DiffusionSolver(y(200, 0.002, 50.0, 30.0, 300.0, 0.003), G)
    for _ in range(200):
        s.evolve(1, 10 * YR)


def ec():
    s = EvolvingChannelSolver(y(20, 0.005, 100.0, 60.0, 500.0, 0.006), G, Xi=0.1, k_w=4.88e-4)
    for _ in range(40):
        s.evolve(1, 5 * YR)


with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for name, f in (("finite volume, 600 nodes, 200 steps", fv),
                    ("diffusion, 600 nodes, 200 steps", diff),
                    ("evolving channel, 60 nodes, 40 steps", ec)):
        print("%-40s %.3f s" % (name, best(f)))
