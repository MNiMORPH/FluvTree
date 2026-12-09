"""
The finite-volume solver with rock under the alluvium (segment field ``z_floor``):
two fields per node, the surface ``z`` and the rock ``z_r``, in one Newton solve.

What each test reads is the quantity the mechanism sets:
- bare rock: the surface, against StreamPower's n = 1 sweep (the rock row alone);
- thick cover: the surface, against the solver without rock (the cover at 1);
- no rock: a hash of the beds and widths of a short run, pinned before the rock
  was added (the path without rock untouched);
- the mixed reach: the alluvium stored, from the grid alone (width x cell length x
  thickness), against the step's own BDF2 identity with the boundary fluxes;
- the Jacobian: its blocks against central differences of the residual;
- downhill only: the rock under an adverse surface slope over ponded alluvium;
- h >= 0: the thinnest alluvium after BDF2 steps that strip a reach to its rock.
"""

import hashlib
import warnings

import numpy as np
import pytest

from fluvtree.processes import SandBed, StreamPower, build_network
from fluvtree.processes.alluvial import UnconfinedValleyWarning
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
H = 0.5
K, M = 1e-9, 0.5
U = 1e-3 / YR


def _y(z=None, **kw):
    """Two heads of 6 nodes at 300 m^3/s joining a trunk of 8 at 600, dx = 1 km."""
    x = [1e3 * np.arange(6), 1e3 * np.arange(6), 1e3 * np.arange(6, 14)]
    if z is None:
        z = [1e-3 * (14e3 - xi) for xi in x]
    return build_network([[], [], [0, 1]], [[2], [2], []], x,
                         [np.asarray(zi, float).copy() for zi in z],
                         [np.full(6, 300.0)] * 2 + [np.full(8, 600.0)],
                         [np.full(6, 400.0)] * 2 + [np.full(8, 800.0)],
                         x_bl=14e3, z_bl=0.0, **kw)


def _reach(z, z_r, nx, **kw):
    """One reach of ``nx`` nodes, dx = 1 km, 300 m^3/s in a 400 m valley."""
    x = 1e3 * np.arange(nx)
    rn = build_network([[]], [[]], [x], [np.asarray(z, float).copy()],
                       [np.full(nx, 300.0)], [np.full(nx, 400.0)],
                       x_bl=1e3 * nx, z_bl=0.0, **kw)
    rn.set_segment_field(0, "z_floor", np.asarray(z_r, float).copy())
    return rn


def _field(rn, name):
    return np.concatenate([rn.get_segment_field(s, name) for s in rn.segment_ids])


def _set_rock(rn, z_r):
    for s, zi in zip(rn.segment_ids, z_r):
        rn.set_segment_field(s, "z_floor", np.asarray(zi, float).copy())


def _rock_solver(rn, **kw):
    return FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=kw.pop("K", K),
                              rock_m=M, **kw)


def _bare_pair():
    sp, fv = _y(Q_s_0=0.0), _y(Q_s_0=0.0)
    _set_rock(fv, [sp.get_segment_field(s, "z") for s in sp.segment_ids])
    return sp, fv


# --------------------------------------------------------------------------- #
# The two limits: bare rock and thick cover
# --------------------------------------------------------------------------- #

def test_bare_rock_reaches_the_stream_power_steady_state():
    sp, fv = _bare_pair()
    StreamPower(sp, K=K, m=M, U=U).step(dt=1e12, nt=300)
    s = _rock_solver(fv)
    s.evolve(nt=300, dt=1e12, tol=1e-10, uplift=U, step_control=False)
    assert np.max(np.abs(_field(fv, "z") - _field(sp, "z"))) < 1e-9
    assert np.all(_field(fv, "z") == _field(fv, "z_floor"))       # no alluvium


def test_bare_rock_backward_euler_is_the_stream_power_sweep():
    sp, fv = _bare_pair()
    StreamPower(sp, K=K, m=M, U=U).step(dt=2e10, nt=5)
    s = _rock_solver(fv)
    for _ in range(5):
        s._zold2 = None                              # backward Euler: no history
        s.evolve(nt=1, dt=2e10, tol=1e-10, uplift=U, step_control=False)
    assert np.max(np.abs(_field(fv, "z") - _field(sp, "z"))) < 1e-12
    assert np.max(np.abs(_field(fv, "z") - _field(_y(Q_s_0=0.0), "z"))) > 1e-2


def test_thick_cover_is_the_solver_without_rock():
    one, two = _y(Q_s_0=0.05), _y(Q_s_0=0.05)
    _set_rock(two, [two.get_segment_field(s, "z") - 1000.0 for s in two.segment_ids])
    FiniteVolumeSolver(one, SAND).evolve(nt=4, dt=3e9, tol=1e-10)
    _rock_solver(two).evolve(nt=4, dt=3e9, tol=1e-10)
    z0 = _field(_y(Q_s_0=0.0), "z")
    assert np.max(np.abs(_field(one, "z") - z0)) > 0.1               # a real change
    assert np.max(np.abs(_field(two, "z") - _field(one, "z"))) < 1e-12


def test_without_rock_the_path_is_bit_identical():
    """The run of docs/analysis-door3/hash_no_rock.py, hashed at 446b3be (before
    the rock was added) and at c791e67."""
    X = np.arange(0.0, 200e3 + 1.0, 2e3)
    B = np.where(X < 100e3, 1500.0, 20000.0)
    xs = [np.arange(0, 20e3 + 1, 2e3)] * 2 + [np.arange(22e3, 60e3 + 1, 2e3)]

    def y():
        return build_network(
            [[], [], [0, 1]], [[2], [2], []], [xi.copy() for xi in xs],
            [2e-4 * (62e3 - xi) for xi in xs],
            [np.full(xi.size, q) for xi, q in zip(xs, (300.0, 300.0, 600.0))],
            [np.full(xi.size, b) for xi, b in zip(xs, (400.0, 400.0, 900.0))],
            x_bl=62e3, z_bl=0.0, Q_s_0=0.02)

    def reach():
        return build_network(
            [[]], [[]], [X], [1.5e-4 * (X[-1] + 2e3 - X)], [np.full(X.size, 12000.0)],
            [B], x_bl=X[-1] + 2e3, z_bl=0.0,
            Q_s_0=3.0 * SAND.sediment_discharge_fixed_width(12000.0, 1.5e-4, 1500.0))

    h = hashlib.sha256()
    for build, confined in ((y, True), (y, False), (reach, True)):
        rn = build()
        s = FiniteVolumeSolver(rn, SAND, valley_confined=confined)
        for _ in range(4):
            s.evolve(nt=3, dt=3e9)
        for seg in rn.segment_ids:
            h.update(np.asarray(rn.get_segment_field(seg, "z")).tobytes())
            h.update(np.asarray(rn.get_segment_field(seg, "b")).tobytes())
    assert h.hexdigest() == \
        "1e60655c3dbf2076e5aca05e6eb5cf98ce9d2ca0dd2f3e6b88a37a665c72796e"


# --------------------------------------------------------------------------- #
# Conservation and the Jacobian
# --------------------------------------------------------------------------- #

def test_mixed_reach_conserves_the_alluvium():
    """Alluvial upstream (6 H), bare rock downstream, erodible rock and uplift:
    a A^{n+1} - b A^n + c A^{n-1} = dt (in - out + source), A from the grid."""
    nx, dt = 12, 3e9
    x = 1e3 * np.arange(nx)
    z0 = 1e-3 * (1e3 * nx - x)
    z_r0 = z0 - np.where(x < 6e3, 3.0, 0.0)
    rn = _reach(z0, z_r0, nx, S0=1e-3)
    s = _rock_solver(rn)
    # every cell 1 km long: half a spacing to each neighbor, the ghost half-cell
    # at the head, and half the 1 km to base level at the outlet
    store = (1.0 - SAND.lambda_p) * 400.0 * 1e3

    def alluvium():
        return float(np.sum(store * (_field(rn, "z") - _field(rn, "z_floor"))))

    A = [alluvium()]
    for k in range(6):
        s.evolve(nt=1, dt=dt, tol=1e-10, uplift=0.5e-3 / YR, step_control=False)
        A.append(alluvium())
        a, b, c = (1.0, 1.0, 0.0) if k == 0 else (1.5, 2.0, 0.5)
        q_in, q_out = s.boundary_fluxes()
        lhs = a * A[-1] - b * A[-2] + (c * A[-3] if c else 0.0)
        assert lhs == pytest.approx(dt * (q_in - q_out), rel=1e-9, abs=1e-9 * dt * q_in)
    assert np.min(_field(rn, "z_floor") - (z_r0 + 6 * dt * 0.5e-3 / YR)) < -1e-2


def test_jacobian_blocks_match_finite_differences():
    """The Y network with alluvium from 0 to 3 H, a BDF2-weighted step, and two
    trunk faces inside the band of the downhill-only rule."""
    rng = np.random.default_rng(1)
    rn = _y(Q_s_0=0.01)
    zt = rn.get_segment_field(2, "z").copy()
    zt[1] = zt[2] + 2e-6 * 1e3                       # S = 0.4 eps
    zt[0] = zt[1] - 3e-6 * 1e3                       # S = -0.6 eps
    rn.set_segment_field(2, "z", zt)
    _set_rock(rn, [rn.get_segment_field(s, "z") - rng.uniform(0, 3 * H, n)
                   for s, n in zip(rn.segment_ids, (6, 6, 8))])
    s = _rock_solver(rn, K=1e-8)
    s._take_reach()
    s._read_rock_law()
    n = s._n
    src = lambda y: np.concatenate([np.zeros(n), np.full(n, U)])
    y = np.concatenate([_field(rn, "z"), _field(rn, "z_floor")])
    a, dt = 1.5, 1e9
    Vhist = 1.01 * s._conserved(y)
    J = s._jacobian(y, a, dt)[0].toarray()
    Jfd = np.empty_like(J)
    for k in range(2 * n):
        e = np.zeros(2 * n)
        e[k] = 1e-6
        Jfd[:, k] = (s._residual(y + e, a, Vhist, dt, src)
                     - s._residual(y - e, a, Vhist, dt, src)) / 2e-6
    for r in (slice(0, n), slice(n, 2 * n)):
        for c in (slice(0, n), slice(n, 2 * n)):
            assert np.max(np.abs(J[r, c] - Jfd[r, c])) < 1e-6 * np.max(np.abs(Jfd[r, c]))


# --------------------------------------------------------------------------- #
# Downhill only, and h >= 0 under BDF2
# --------------------------------------------------------------------------- #

def test_rock_is_not_raised_under_an_adverse_slope():
    """Rock steps up 5 m at x = 8 km; H of alluvium upstream of the step, so the
    surface rises 3.5 m into it. No supply, no uplift: the rock must not rise."""
    x = 1e3 * np.arange(12)
    z_r0 = 1e-3 * (12e3 - x) + np.where(x >= 8e3, 5.0, 0.0)
    z0 = z_r0 + np.where(x >= 8e3, 0.0, H)
    rn = _reach(z0, z_r0, 12, Q_s_0=0.0)
    _rock_solver(rn, K=1e-8).evolve(nt=1, dt=3e8, tol=1e-10, step_control=False)
    assert _field(rn, "z")[7] < _field(rn, "z")[8]         # still adverse
    assert np.max(_field(rn, "z_floor") - z_r0) <= 0.0


def test_bdf2_does_not_take_the_alluvium_below_the_rock():
    """A fixed floor under 1 m of alluvium, no supply: the reach is stripped to
    rock. BDF2 alone takes the thinnest alluvium to -9.5 m by step 3
    (docs/analysis-door3/bdf2_bound_before.out)."""
    x = 1e3 * np.arange(20)
    z0 = 1e-3 * (20e3 - x)
    rn = _reach(z0, z0 - 1.0, 20, Q_s_0=0.0)
    s = _rock_solver(rn, K=0.0)
    for _ in range(3):
        s.evolve(nt=1, dt=1e10, tol=1e-10, step_control=False)
        assert np.min(_field(rn, "z") - _field(rn, "z_floor")) > -1e-10


# --------------------------------------------------------------------------- #
# Inputs of a fitted bedrock profile: the rock law's own discharge, base level
# in time
# --------------------------------------------------------------------------- #

def _area_reach(rock=True, wave=10.0):
    """100 nodes, dx = 150 m, drainage area A from 1e6 to 8.3e8 m^2 (the range of
    the Whitewater fit), bare rock, slope 1e-2 with undulations of ``wave`` [m]
    (at 20 m the slope touches zero). With ``rock``: the discharge the alluvium
    sees, Q = 1e-7 A, and the field A for the rock law; else Q = A, as
    StreamPower is given it."""
    x = 150.0 * np.arange(100)
    A = 1e6 + 8.3e8 * (x / x[-1]) ** 2
    z = 1e-2 * (15e3 - x) + wave * np.sin(x / 2e3)
    rn = build_network([[]], [[]], [x], [z], [1e-7 * A if rock else A],
                       [np.full(100, 100.0)], x_bl=15e3, z_bl=0.0, Q_s_0=0.0)
    if rock:
        rn.set_segment_field(0, "A", A)
        rn.set_segment_field(0, "z_floor", z.copy())
    return rn


def _falling(t):
    return -2e-3 * t / YR                            # base level falls 2 mm/yr


def test_rock_law_on_drainage_area_is_stream_power():
    """Backward Euler, base level falling: the coupled solve with the rock law on
    the field A against StreamPower given Q = A, without a warning."""
    Kr, m, dt = 1e-14, 0.45, 1e10
    sp, fv = _area_reach(rock=False), _area_reach()
    s = FiniteVolumeSolver(fv, SAND, floor_scale=H, rock_K=Kr, rock_m=m,
                           rock_discharge="A")
    p = StreamPower(sp, K=Kr, m=m)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        for k in range(20):
            sp.set_z_bl(_falling((k + 1) * dt))
            p.step(dt=dt)
            s._zold2 = None                          # backward Euler: no history
            s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False,
                     base_level=_falling)
    assert np.max(np.abs(_field(fv, "z") - _field(sp, "z"))) < 1e-9
    assert np.max(np.abs(_field(fv, "z") - _field(_area_reach(), "z"))) > 0.1


def test_whitewater_like_reach_converges_with_the_rock_law_on_area():
    """Slopes that touch zero, the rock law on A, the alluvium's closure on its
    own discharge: 100 BDF2 steps without a warning, the rock cut by the rate on
    A. (With Q = A for the coupled solve as well, this case gave 96
    non-convergence warnings; docs/analysis-door3/area_and_base_level.out.)"""
    rn = _area_reach(wave=20.0)
    z0 = _field(rn, "z")
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-14, rock_m=0.45,
                           rock_discharge="A")
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        s.evolve(nt=100, dt=1e10, tol=1e-10, step_control=False,
                 base_level=_falling)
    assert np.max(z0 - _field(rn, "z_floor")) > 10.0


def test_base_level_in_time_keeps_the_bdf2_history():
    """Three calls of one step are the one call of three steps, to the bit: the
    base level set by ``base_level`` does not restart BDF2 between calls."""
    runs = []
    for calls, nt in ((1, 3), (3, 1)):
        rn = _area_reach()
        s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-15, rock_m=0.45,
                               rock_discharge="A")
        for _ in range(calls):
            s.evolve(nt=nt, dt=1e10, tol=1e-10, step_control=False,
                     base_level=_falling)
        assert rn.get_node_field(rn.outlet_node(), "z_bl") == _falling(3e10)
        runs.append(_field(rn, "z"))
    assert np.array_equal(runs[0], runs[1])


# --------------------------------------------------------------------------- #
# The front end: SandBed / GravelBed / DiffusionProcess with rock
# --------------------------------------------------------------------------- #

def test_front_end_routes_rock_to_the_finite_volume_solver():
    for confined in (True, False):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UnconfinedValleyWarning)
            p = SandBed(_y(Q_s_0=0.0), D=0.5e-3, n=0.035, tau_crit_bank=6.0,
                        valley_confined=confined, rock_K=K, floor_scale=H)
        assert isinstance(p.solver, FiniteVolumeSolver)
        assert p.solver.valley_confined is confined


def test_front_end_bare_rock_steady_state_is_stream_power():
    """Uplift raises the rock (not the alluvium): the steady state of StreamPower."""
    sp, fv = _bare_pair()
    StreamPower(sp, K=K, m=M, U=U).step(dt=1e12, nt=300)
    p = SandBed(fv, D=0.5e-3, n=0.035, tau_crit_bank=6.0, rock_K=K, rock_m=M,
                floor_scale=H, uplift=U, tol=1e-10)
    p.step(dt=1e12, nt=300)
    assert np.max(np.abs(_field(fv, "z") - _field(sp, "z"))) < 1e-9


def test_front_end_rock_K_may_be_reset_between_steps():
    _, fv = _bare_pair()
    p = SandBed(fv, D=0.5e-3, n=0.035, tau_crit_bank=6.0, rock_K=K, rock_m=M,
                floor_scale=H)
    p.step(dt=1e10)
    z_r = _field(fv, "z_floor")
    assert np.max(np.abs(z_r - _field(_y(Q_s_0=0.0), "z"))) > 1e-4
    p.rock_K = [0.0, 0.0, K]                  # the heads become a fixed floor
    p.step(dt=1e10)
    assert np.array_equal(_field(fv, "z_floor")[:12], z_r[:12])
    assert np.all(_field(fv, "z_floor")[12:] < z_r[12:])


def test_step_control_reaches_the_solver_from_the_process():
    """A tolerance the full step cannot reach: with step control the step is
    covered in shorter ones; without it, in one, with a warning."""
    nx = 10
    zr = 1e-3 * (1e3 * nx - 1e3 * np.arange(nx))
    substeps = {}
    for control in (True, False):
        rn = _reach(zr + 0.5, zr, nx, Q_s_0=0.0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UnconfinedValleyWarning)
            p = SandBed(rn, D=0.5e-3, n=0.035, tau_crit_bank=6.0, rock_K=K,
                        rock_m=M, floor_scale=H, tol=1e-14, step_control=control)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p.step(1e3 * YR)
        substeps[control] = (p.solver.last_substeps,
                             any("did not converge" in str(x.message) for x in w))
    assert substeps[True][0] > 1 and substeps[False] == (1, True)
