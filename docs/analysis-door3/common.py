"""Small networks shared by the door-3 checks: a Y (two heads, a confluence, a
trunk) and their rock fields."""
import numpy as np

from fluvtree.processes import build_network
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def y_network(z=None, Q_s_0=None, S0=None, dx=1e3, nh=6, nt=8, Qh=300.0,
              B=400.0):
    """Two heads of ``nh`` nodes, ``Qh`` each, joining a trunk of ``nt`` nodes."""
    up, down = [[], [], [0, 1]], [[2], [2], []]
    x = [dx * np.arange(nh), dx * np.arange(nh), dx * np.arange(nh, nh + nt)]
    x_bl = dx * (nh + nt)
    if z is None:
        z = [1e-3 * (x_bl - xi) for xi in x]
    Q = [np.full(nh, Qh), np.full(nh, Qh), np.full(nt, 2 * Qh)]
    Bs = [np.full(nh, B), np.full(nh, B), np.full(nt, 2 * B)]
    kw = {}
    if Q_s_0 is not None:
        kw["Q_s_0"] = Q_s_0
    if S0 is not None:
        kw["S0"] = S0
    return build_network(up, down, x, [np.asarray(zi, float).copy() for zi in z],
                         Q, Bs, x_bl=x_bl, z_bl=0.0, **kw)


def set_rock(rn, z_r):
    for s, zr in zip(rn.segment_ids, z_r):
        rn.set_segment_field(s, "z_floor", np.asarray(zr, float).copy())


def get(rn, name):
    return [np.asarray(rn.get_segment_field(s, name), float).copy()
            for s in rn.segment_ids]
