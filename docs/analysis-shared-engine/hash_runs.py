"""Hash short runs of FiniteVolumeSolver and DiffusionSolver, path by path, so that
each commit of the shared-engine extraction can be shown bit-identical.

Each case runs a few steps and hashes every segment field the solver writes (z, b,
wall_bound, z_floor, the depths with hydraulics), the network clock, the counters
the solver leaves (last_substeps, last_iterations), Diffusion's step weights, the
warnings issued (category and text), and how many times each nonlinear solve was
called (a monkeypatch on the instance that counts and passes through: it shows that
a fallback or a halving acted, and that it still acts the same way). One line per
case, then one hash of them all.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-shared-engine/hash_runs.py
"""
import hashlib
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import DiffusionSolver, FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
GRAVEL = GravelClosure(D=0.02)


def y_network(S=1e-3, Qh=300.0, Bh=400.0, Q_s_0=0.02, dx=2e3, nh=8, nt=12):
    """Two heads of ``nh`` nodes joining a trunk of ``nt``."""
    up, down = [[], [], [0, 1]], [[2], [2], []]
    x = [dx * np.arange(nh), dx * np.arange(nh), dx * np.arange(nh, nh + nt)]
    x_bl = dx * (nh + nt)
    z = [S * (x_bl - xi) for xi in x]
    Q = [np.full(nh, Qh), np.full(nh, Qh), np.full(nt, 2 * Qh)]
    B = [np.full(nh, Bh), np.full(nh, Bh), np.full(nt, 2 * Bh)]
    return build_network(up, down, x, z, Q, B, x_bl=x_bl, z_bl=0.0, Q_s_0=Q_s_0)


def regime_reach():
    """A sand reach that changes from wall-bound to self-formed halfway."""
    X = np.arange(0.0, 200e3 + 1.0, 2e3)
    B = np.where(X < 100e3, 1500.0, 20000.0)
    Q_s_0 = 3.0 * SAND.sediment_discharge_fixed_width(12000.0, 1.5e-4, 1500.0)
    return build_network([[]], [[]], [X], [1.5e-4 * (X[-1] + 2e3 - X)],
                         [np.full(X.size, 12000.0)], [B], x_bl=X[-1] + 2e3,
                         z_bl=0.0, Q_s_0=Q_s_0)


def stripped_reach(h0=2.0, nx=20, dx=1e3):
    """Alluvium h0 on a fixed rock floor, no supply: stripped to the rock (BDF2
    leaves nodes below the rock without the Euler fallback)."""
    x = dx * np.arange(nx)
    z0 = 1e-3 * (dx * nx - x)
    rn = build_network([[]], [[]], [x], [z0.copy()], [np.full(nx, 300.0)],
                       [np.full(nx, 400.0)], x_bl=dx * nx, z_bl=0.0, Q_s_0=0.0)
    rn.set_segment_field(0, "z_floor", z0 - h0)
    return rn


def area_reach():
    """Bare rock with undulations, the rock law on drainage area (as
    docs/analysis-door3/area_and_base_level.py, shorter)."""
    nx, dx = 60, 150.0
    x = dx * np.arange(nx)
    A = 1e6 + (8.3e8 - 1e6) * (x / x[-1]) ** 2
    z = 1e-2 * (dx * nx - x) + 20.0 * np.sin(2 * np.pi * x / 3e3) * 1e-1
    rn = build_network([[]], [[]], [x], [z.copy()], [1e-7 * A], [np.full(nx, 50.0)],
                       x_bl=dx * nx, z_bl=0.0, Q_s_0=0.0)
    rn.set_segment_field(0, "A", A)
    rn.set_segment_field(0, "z_floor", z.copy())
    return rn


def backwater_reach(engineered):
    Q, S0, B = 12000.0, 1.5e-4, 1500.0
    H_N = float(SAND.flow_depth_fixed_width(Q, S0, B))
    x = np.arange(0.0, 100e3 + 1.0, 1e3)
    x_bl = x[-1] + 1e3
    Q_s_0 = float(SAND.sediment_discharge_fixed_width(
        Q, S0, min(B, SAND.channel_width(Q, S0))))
    rn = build_network([[]], [[]], x=[x], z=[S0 * (x_bl - x)], Q=[np.full(x.size, Q)],
                       B=[np.full(x.size, B)], x_bl=x_bl, z_bl=0.0, Q_s_0=Q_s_0)
    if engineered:
        rn.set_segment_field(0, "b_engineered", np.full(x.size, B))
    return rn, GraduallyVariedFlow(3 * H_N)


def eroding_reach():
    """Twice the equilibrium slope, no supply (tests/test_bdf2_step_ratio.py)."""
    X = np.arange(0.0, 50e3 + 1, 1e3)
    return build_network([[]], [[]], x=[X.copy()], z=[4e-4 * (X[-1] + 1e3 - X)],
                         Q=[np.full(X.size, 1000.0)], B=[np.full(X.size, 2000.0)],
                         x_bl=X[-1] + 1e3, z_bl=0.0, Q_s_0=0.0)


def floor_reach(depth, Q_s_0):
    """tests/test_bdf2_floor_bound.py: a tapered floor 'depth' under the upper half."""
    X = np.arange(0.0, 200e3 + 1.0, 2e3)
    z0 = 1.5e-4 * (X[-1] + 2e3 - X)
    floor = np.where(X < 100e3, z0 - depth, z0 - 1000.0)
    rn = build_network([[]], [[]], x=[X.copy()], z=[z0.copy()],
                       Q=[np.full(X.size, 12000.0)], B=[np.full(X.size, 1.0e6)],
                       x_bl=X[-1] + 2e3, z_bl=0.0, Q_s_0=Q_s_0)
    rn.set_segment_field(0, "z_floor", floor.copy())
    return rn


def count(solver, name, calls):
    inner = getattr(solver, name)

    def counted(*args, **kw):
        calls[name] = calls.get(name, 0) + 1
        return inner(*args, **kw)
    setattr(solver, name, counted)


# --------------------------------------------------------------------------- #
# The cases: (name, function building the network and solver and running it)
# --------------------------------------------------------------------------- #

def fv(build, closure, confined=True, calls=None, **kw):
    rn = build()
    s = FiniteVolumeSolver(rn, closure, valley_confined=confined, **kw)
    count(s, "_newton", calls)
    return rn, s


def case_fv_sand_y(calls, confined):
    rn, s = fv(y_network, SAND, confined, calls)
    for _ in range(4):
        s.evolve(nt=3, dt=3e9)
    return rn, s


def case_fv_gravel_y(calls, confined):
    rn, s = fv(lambda: y_network(S=5e-3, Qh=100.0, Bh=60.0, Q_s_0=0.01), GRAVEL,
               confined, calls)
    for _ in range(4):
        s.evolve(nt=3, dt=3e8)
    return rn, s


def case_fv_regime(calls):
    rn, s = fv(regime_reach, SAND, True, calls)
    for _ in range(4):
        s.evolve(nt=3, dt=3e9)
    return rn, s


def case_fv_halving(calls):
    """Few iterations allowed on long steps: halved, then grown by 10 % a step."""
    rn, s = fv(y_network, SAND, True, calls)
    for _ in range(3):
        s.evolve(nt=2, dt=1e11, tol=1e-9, max_iter=3)
    return rn, s


def case_fv_step_ratio(calls):
    """step_control=False and a step 10 times the last (no step-ratio limit here)."""
    rn, s = fv(y_network, SAND, True, calls)
    for dt in (1e9, 1e9, 1e10, 1e10, 2e9):
        s.evolve(nt=1, dt=dt, step_control=False)
    return rn, s


def case_fv_rock_euler(calls):
    """Rock under thin alluvium, stripped: the per-node Euler fallback acts."""
    rn, s = fv(stripped_reach, SAND, True, calls, floor_scale=0.5)
    for _ in range(6):
        s.evolve(nt=1, dt=1e10, tol=1e-10, step_control=False)
    for _ in range(2):
        s.evolve(nt=2, dt=1e10, tol=1e-10)
    return rn, s


def case_fv_rock_y(calls):
    """The Y with rock 1 m under the bed, incision and uplift, unconfined."""
    def build():
        rn = y_network(Q_s_0=0.01)
        for seg in rn.segment_ids:
            rn.set_segment_field(seg, "z_floor", rn.get_segment_field(seg, "z") - 1.0)
        return rn
    rn, s = fv(build, SAND, False, calls, floor_scale=0.5, rock_K=1e-9)
    for _ in range(4):
        s.evolve(nt=2, dt=3e9, tol=1e-10, uplift=1e-3 / YR)
    return rn, s


def case_fv_base_level(calls):
    """Bare rock, the rock law on area, base level falling in time."""
    rn, s = fv(area_reach, SAND, True, calls, floor_scale=0.5, rock_K=1e-14,
               rock_m=0.45, rock_discharge="A")
    for _ in range(3):
        s.evolve(nt=4, dt=1e10, tol=1e-10,
                 base_level=lambda t: -2e-3 / YR * t)
    return rn, s


def case_fv_backwater(calls, engineered):
    rn, hyd = backwater_reach(engineered)
    s = FiniteVolumeSolver(rn, SAND, hydraulics=hyd)
    count(s, "_newton_coupled", calls)
    for _ in range(2):
        s.evolve(nt=1, dt=5 * YR)
    s.evolve(nt=1, dt=5 * YR, max_iter=3, step_control=False)
    return rn, s


def case_diff_stencil_ratio(calls):
    """Self-formed stencil, fixed Picard iterations; then a step 20 times the
    last (step-ratio restart) and one 2.4 times."""
    rn = eroding_reach()
    s = DiffusionSolver(rn, SAND)
    for _ in range(3):
        s.evolve(nt=1, dt=20 * YR)
    s.evolve(nt=1, dt=400 * YR)
    s.evolve(nt=2, dt=960 * YR)
    return rn, s


def case_diff_capped(calls, iteration):
    rn = eroding_reach()
    s = DiffusionSolver(rn, SAND, width_mode="capped")
    count(s, "_newton_step", calls)
    for dt in (20, 20, 20, 400, 900):
        s.evolve(nt=1, dt=dt * YR, tol=1e-9, max_iter=500, iteration=iteration)
    return rn, s


def case_diff_floor(calls, iteration, max_iter):
    """Tapered floor, stripped: the per-node Euler fallback acts."""
    rn = floor_reach(3.0, 0.1 * SAND.sediment_discharge(12000.0, 1.5e-4))
    s = DiffusionSolver(rn, SAND, width_mode="capped", floor_scale=1.0)
    count(s, "_newton_step", calls)
    for _ in range(5):
        s.evolve(nt=1, dt=1e11, tol=1e-10, max_iter=max_iter, iteration=iteration)
    return rn, s


CASES = [
    ("fv sand Y confined", lambda c: case_fv_sand_y(c, True)),
    ("fv sand Y unconfined", lambda c: case_fv_sand_y(c, False)),
    ("fv gravel Y confined", lambda c: case_fv_gravel_y(c, True)),
    ("fv gravel Y unconfined", lambda c: case_fv_gravel_y(c, False)),
    ("fv sand regime switch", case_fv_regime),
    ("fv step halving", case_fv_halving),
    ("fv step ratio 10", case_fv_step_ratio),
    ("fv rock, Euler fallback", case_fv_rock_euler),
    ("fv rock Y, uplift", case_fv_rock_y),
    ("fv rock, base_level", case_fv_base_level),
    ("fv backwater", lambda c: case_fv_backwater(c, False)),
    ("fv backwater engineered", lambda c: case_fv_backwater(c, True)),
    ("diff stencil, ratio", case_diff_stencil_ratio),
    ("diff capped Picard", lambda c: case_diff_capped(c, "picard")),
    ("diff capped Newton", lambda c: case_diff_capped(c, "newton")),
    ("diff floor Picard", lambda c: case_diff_floor(c, "picard", 3000)),
    ("diff floor auto", lambda c: case_diff_floor(c, "auto", 3)),
    ("diff floor Newton", lambda c: case_diff_floor(c, "newton", 500)),
]

FIELDS = ("z", "b", "wall_bound", "z_floor", "h", "water_surface")


def run(name, case):
    calls = {}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        rn, s = case(calls)
    h = hashlib.sha256()
    for seg in rn.segment_ids:
        for f in FIELDS:
            try:
                h.update(np.asarray(rn.get_segment_field(seg, f), float).tobytes())
            except KeyError:
                pass
    h.update(np.float64(rn.graph.graph.get("t", 0.0)).tobytes())
    for attr in ("last_substeps", "last_iterations"):
        h.update(repr(getattr(s, attr, None)).encode())
    weights = getattr(s, "_step_weights", None)
    if weights is not None:
        for k in "abc":
            h.update(np.asarray(weights[k], float).tobytes())
    msgs = ["%s: %s" % (x.category.__name__, x.message) for x in w]
    h.update("\n".join(msgs).encode())
    h.update(repr(sorted(calls.items())).encode())
    euler = "" if weights is None else "  Euler nodes %d" % int(
        np.sum(weights["a"] == 1.0))
    print("%-26s %s  substeps %s  solves %s  warnings %d%s" % (
        name, h.hexdigest()[:16], getattr(s, "last_substeps", "-"),
        sum(calls.values()) if calls else "-", len(msgs), euler))
    return h.hexdigest()


if __name__ == "__main__":
    total = hashlib.sha256()
    for name, case in CASES:
        total.update(run(name, case).encode())
    print("all", total.hexdigest())
