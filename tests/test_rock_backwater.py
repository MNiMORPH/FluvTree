"""
Rock under the alluvium with backwater: the bed, the rock and the flow depth of
every node in one Newton solve (FiniteVolumeSolver with ``z_floor`` and
``hydraulics``).

What each test reads is the quantity the mechanism sets:
- the Jacobian: every block, against central differences of the residual;
- conservation: the alluvium stored (bed less rock, from the grid) against the
  step's fluxes through the boundaries and the source, step by step;
- the bound: the thinnest alluvium after steps that strip a reach to its rock;
- a deep lake: the rock cut under it against the rock cut upstream of it;
- deep rock: the bed against the run with backwater and no rock;
- the inner lake: the bed change at the river's mouth and in the lake.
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


# --------------------------------------------------------------------------- #
# Conservation and the bound
# --------------------------------------------------------------------------- #

def _thin_cover(cover, Q_s_0, K=1e-8, nx=20):
    x = 1e3 * np.arange(nx)
    z = 1e-3 * (nx * 1e3 - x)
    rn = _reach(z, z - cover, Q_s_0, None)
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=K, rock_m=0.5,
                           hydraulics=GraduallyVariedFlow(8.0))
    return rn, s, z


def _alluvium(s, rn):
    """Alluvium stored on the grid: cell length x (V(z) - V(z_r)) [m^3]."""
    z, z_r = _field(rn, "z"), _field(rn, "z_floor")
    return float(np.sum(s.cell_length * (s.geometry.storage_volume(z)
                                         - s.geometry.storage_volume(z_r))))


def test_alluvium_is_conserved_step_by_step():
    """Backward-Euler steps (history dropped before each): the change of the
    alluvium stored equals dt (in - out + source), with the fluxes of the bed at
    the step's end, while the rock is cut under part of the reach."""
    rn, s, z0 = _thin_cover(0.3, 0.02)
    rate = 2e-3 / YR                                     # a source of alluvium
    dt = 3e8
    errors, cut = [], []
    for _ in range(4):
        V0, zr0 = _alluvium(s, rn), _field(rn, "z_floor").copy()
        s._zold2 = None
        s.evolve(nt=1, dt=dt, tol=1e-11, step_control=False, source_rate=rate)
        q_in, q_out = s.boundary_fluxes()
        source = float(np.sum(rate * s.cell_length * s.geometry.storage_jacobian(
            _field(rn, "z"))))
        errors.append((_alluvium(s, rn) - V0 - dt * (q_in - q_out + source))
                      / (dt * q_in))
        cut.append(np.max(zr0 - _field(rn, "z_floor")))
    assert min(cut) > 1e-3                         # the rock is being cut
    assert np.max(np.abs(errors)) < 1e-8, errors


def test_alluvium_never_goes_negative():
    """A thin cover and no supply: the reach is stripped to its rock over BDF2
    steps, and the bed never falls below the rock."""
    rn, s, z0 = _thin_cover(0.05, 0.0)
    for _ in range(6):
        s.evolve(nt=1, dt=3e8)
        z, z_r = _field(rn, "z"), _field(rn, "z_floor")
        assert np.min(z - z_r) >= -1e-9, np.min(z - z_r)
    assert np.sum(z - z_r < 1e-3) > 5                    # stripped to rock


# --------------------------------------------------------------------------- #
# Rock under a lake; rock buried deep
# --------------------------------------------------------------------------- #

def test_rock_under_a_deep_lake_is_not_cut():
    """Bare rock on a slope of 1e-3, no supply, the outlet water 25 m above base
    level: the rock is cut upstream of the lake at the bed slope, and under the
    lake (friction slope near zero) not at all. The channel fills its valley
    (an engineered width): a self-formed channel narrows in a backwater
    (fluvtree.hydraulics, "Known error"), and its friction slope then falls
    only as 1/h."""
    nx = 30
    x = 1e3 * np.arange(nx)
    z = 1e-3 * (nx * 1e3 - x)
    rn = _reach(z, z, 0.0, None, engineered=True)
    hyd = GraduallyVariedFlow(25.0)
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-8, rock_m=0.5,
                           hydraulics=hyd)
    s.evolve(nt=5, dt=3e8)
    cut = z - _field(rn, "z_floor")
    depth = _field(rn, "h")
    lake, river = depth > 10.0, slice(0, 5)        # the five nodes at the head
    assert lake.sum() >= 5 and depth[river].max() < 1.5
    assert cut[river].min() > 0.1
    assert cut[lake].max() < 1e-3 * cut[river].min(), (cut[lake].max(),
                                                       cut[river].min())


def test_deep_rock_is_the_backwater_run_without_rock():
    nx = 30
    x = 1e3 * np.arange(nx)
    z = 1e-3 * (nx * 1e3 - x)
    one = _reach(z, z - 200.0, 0.01, None)
    two = build_network([[]], [[]], [x], [z.copy()], [np.full(nx, 300.0)],
                        [np.full(nx, 400.0)], x_bl=nx * 1e3, z_bl=0.0, Q_s_0=0.01)
    FiniteVolumeSolver(one, SAND, floor_scale=H, rock_K=1e-8, rock_m=0.5,
                       hydraulics=GraduallyVariedFlow(8.0)).evolve(nt=5, dt=3e8)
    FiniteVolumeSolver(two, SAND, hydraulics=GraduallyVariedFlow(8.0)).evolve(
        nt=5, dt=3e8)
    assert np.max(np.abs(_field(two, "z") - z)) > 1.0              # a real change
    assert np.max(np.abs(_field(one, "z") - _field(two, "z"))) < 1e-6
    assert np.max(np.abs(_field(one, "h") - _field(two, "h"))) < 1e-6


# --------------------------------------------------------------------------- #
# A lake held by a rock sill inside the river
# --------------------------------------------------------------------------- #

def _inner_lake(backwater):
    """A reach of slope 1e-3, dx = 500 m, with a lake 4 m deep from its mouth
    (node 24, at the sill crest) to a rock sill (node 30, rock at the surface,
    K = 0); rock 200 m deep elsewhere; the supply graded to the river above."""
    dx, nx, S, sill, mouth = 500.0, 40, 1e-3, 30, 24
    x = dx * np.arange(nx)
    z = S * (nx * dx - x)
    crest = z[sill]
    z[:mouth + 1] = crest + S * (x[mouth] - x[:mouth + 1])
    z[mouth + 1:sill] = crest - 4.0
    z_r = z - 200.0
    z_r[sill] = z[sill]
    Q_s = float(SAND.sediment_discharge_fixed_width(
        300.0, S, min(400.0, SAND.channel_width(300.0, S))))
    rn = build_network([[]], [[]], [x], [z.copy()], [np.full(nx, 300.0)],
                       [np.full(nx, 400.0)], x_bl=nx * dx, z_bl=0.0, Q_s_0=Q_s)
    rn.set_segment_field(0, "z_floor", z_r)
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=0.0, hydraulics=(
        GraduallyVariedFlow("normal") if backwater else None))
    for _ in range(5):
        s.evolve(nt=1, dt=0.1 * YR)
    return _field(rn, "z") - z, mouth, sill


def test_inner_lake_builds_a_delta_at_the_lake_surface():
    """With backwater the river slows at the lake surface: its bed rises from
    the head to the mouth, and the first lake node fills while the far end of the
    lake has not been reached (a delta). Under normal flow the same river cuts
    into the lake's upstream margin instead."""
    dz, mouth, sill = _inner_lake(True)
    assert dz[:mouth + 1].min() > 0.0
    assert dz[mouth] > 0.1
    assert dz[mouth + 1] > 1.0 and np.abs(dz[sill - 3:sill]).max() < 0.05
    dz_n, _, _ = _inner_lake(False)
    assert dz_n[mouth] < -0.1                          # the contrast


def test_cover_and_exposure_stay_finite_far_below_the_rock():
    """A Newton trial far below the rock (alluvium -1000 H) must not overflow
    exp(-h/H): the cover, its derivative and the rock rate stay finite."""
    import warnings
    from fluvtree.solvers.finite_volume import FiniteVolumeSolver
    s = FiniteVolumeSolver.__new__(FiniteVolumeSolver)
    s.floor_scale = 0.5
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        g, dg = FiniteVolumeSolver._cover(s, np.array([-1000 * 0.5, 0.0, 2.0]))
    assert np.all(np.isfinite(g)) and np.all(np.isfinite(dg))
