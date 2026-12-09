"""
Rock under the alluvium with backwater: the bed, the rock and the flow depth of
every node in one Newton solve (FiniteVolumeSolver with ``z_floor`` and
``hydraulics``).

What each test reads is the quantity the mechanism sets:
- the Jacobian: every block, against central differences of the residual;
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
H = 0.5


def _reach(z, z_r, Q_s_0, water_level, nx=None, dx=1e3, Q=300.0, B=400.0,
           engineered=False):
    """One reach, dx = 1 km, 300 m^3/s in a 400 m valley, rock ``z_r``."""
    z = np.asarray(z, float)
    x = dx * np.arange(z.size)
    rn = build_network([[]], [[]], [x], [z.copy()], [np.full(z.size, Q)],
                       [np.full(z.size, B)], x_bl=x[-1] + dx, z_bl=0.0,
                       Q_s_0=Q_s_0)
    rn.set_segment_field(0, "z_floor", np.asarray(z_r, float).copy())
    if engineered:
        rn.set_segment_field(0, "b_engineered", np.full(z.size, B))
    return rn


def _field(rn, name):
    return np.concatenate([rn.get_segment_field(s, name) for s in rn.segment_ids])


# --------------------------------------------------------------------------- #
# The Jacobian
# --------------------------------------------------------------------------- #

def test_jacobian_matches_central_differences():
    """Every block of the combined Jacobian against central differences of the
    residual, at a state with bare, thin and thick alluvium, a backwater over the
    lower reach, and a BDF2 step (a per-row weight). The width is engineered so
    that the two dependences the Jacobian leaves out (the cell-scale spread of the
    wall-bound transition; the valley width by the bed) are absent."""
    nx = 12
    x = 1e3 * np.arange(nx)
    z = 1e-3 * (nx * 1e3 - x)
    z_r = z - np.array([0, 0.1, 0.3, 0.6, 1.0, 0, 0.2, 2, 0.05, 0.4, 0.8, 0.3])
    rn = _reach(z, z_r, 0.02, water_level=None, engineered=True)
    hyd = GraduallyVariedFlow(10.0)
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-8, rock_m=0.5,
                           hydraulics=hyd)
    s._read_rock_law()
    n = s._n
    h, _ = hyd.solve(z, s._valley_width(z))
    rng = np.random.default_rng(1)
    y = np.concatenate([z + 0.02 * rng.standard_normal(n), z_r,
                        h * (1 + 0.05 * rng.standard_normal(n))])
    a = np.concatenate([np.full(n, 1.5), np.full(n, 1.2)])
    Vhist = 0.9 * s._conserved(y[:2 * n])
    dt = 3e8

    def src(v):
        return np.concatenate([np.zeros(n), np.full(n, 1e-3 / YR)])

    _, _, J = s._coupled_rock_system(y, a, Vhist, dt, src, True)
    J = J.toarray()
    Jfd = np.zeros_like(J)
    for k in range(3 * n):
        d = 1e-6 * max(abs(y[k]), 1.0) if k < 2 * n else 1e-6 * y[k]
        yp, ym = y.copy(), y.copy()
        yp[k] += d; ym[k] -= d
        Jfd[:, k] = (s._coupled_rock_system(yp, a, Vhist, dt, src, False)[0]
                     - s._coupled_rock_system(ym, a, Vhist, dt, src, False)[0]) \
            / (2 * d)
    # scale each row by its largest entry: the rows are in meters, of very
    # different sizes (alluvium, rock, energy)
    row = np.maximum(np.abs(Jfd).max(axis=1, keepdims=True), 1e-300)
    err = np.abs(J - Jfd) / row
    assert np.all(np.abs(J).max(axis=1) > 0)
    assert err.max() < 1e-5, (np.unravel_index(err.argmax(), err.shape), err.max())
