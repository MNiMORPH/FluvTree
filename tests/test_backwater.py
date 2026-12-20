"""
Backwater: gradually varied flow by the standard step method, and the bed solved
together with the water surface.

What each test reads is the quantity the mechanism sets:
- the water-surface profile: the flow depth at the nodes, against normal depth where
  the flow is uniform and against an independent integration of the gradually
  varied flow equation where it is not;
- the coupling: the friction slope that the sediment flux is given, the change in
  stored sediment against the fluxes through the boundaries, and the depths the
  solver leaves on the network against a fresh solve over the final bed.
"""

import warnings

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from fluvtree.processes import SandBed, GravelBed, build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow, BackwaterWarning
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
G = 9.805
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
Q, S0, B = 12000.0, 1.5e-4, 1500.0
H_N = float(SAND.flow_depth_fixed_width(Q, S0, B))       # normal depth, wall-bound


def _reach(closure=SAND, dx=2e3, length=400e3, water_level="normal", Q_reach=Q,
           S_bed=S0, B_valley=B, engineered=False, Q_s_0=None):
    x = np.arange(0.0, length + 1.0, dx)
    x_bl = x[-1] + dx
    if Q_s_0 is None:
        Q_s_0 = float(closure.sediment_discharge_fixed_width(
            Q_reach, S_bed, min(B_valley, closure.channel_width(Q_reach, S_bed))))
    rn = build_network(
        [[]], [[]], x=[x], z=[S_bed * (x_bl - x)], Q=[np.full(x.size, Q_reach)],
        B=[np.full(x.size, B_valley)], x_bl=x_bl, z_bl=0.0, Q_s_0=Q_s_0)
    if engineered:
        rn.set_segment_field(0, "b_engineered", np.full(x.size, B_valley))
    hyd = GraduallyVariedFlow(water_level)
    return rn, FiniteVolumeSolver(rn, closure, hydraulics=hyd), hyd, x, x_bl


def _profile(solver, hyd):
    z = np.concatenate(solver._pull_z())
    return z, hyd.solve(z, solver._valley_width(z))


# --------------------------------------------------------------------------- #
# The water-surface profile over a given bed
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("closure, Q_reach, S_bed, B_valley", [
    (SAND, Q, S0, B),                              # wall-bound sand
    (SAND, Q, S0, 1.0e6),                          # self-formed sand
    (GravelClosure(D=0.02), 100.0, 0.005, 60.0),   # wall-bound gravel
])
def test_uniform_reach_with_a_normal_outlet_is_normal_flow(closure, Q_reach, S_bed,
                                                           B_valley):
    rn, solver, hyd, x, _ = _reach(closure, Q_reach=Q_reach, S_bed=S_bed,
                                   B_valley=B_valley, length=100e3)
    z, (h, eq) = _profile(solver, hyd)
    b = min(B_valley, float(closure.channel_width(Q_reach, S_bed)))
    assert np.allclose(h, closure.flow_depth_fixed_width(Q_reach, S_bed, b),
                       rtol=1e-9)
    assert np.allclose(eq["S_f"], S_bed, rtol=1e-9)     # friction slope = bed slope
    # and each section carries what the closure gives at that slope and width
    assert np.allclose(eq["Q_s"], closure.sediment_discharge_fixed_width(
        Q_reach, S_bed, b), rtol=1e-9)


def _ode_depths(x, x_bl, h_bl):
    """Depths at ``x`` from the gradually varied flow equation,
    ``dh/dx = (S0 - S_f) / (1 - Fr**2)``, integrated upstream from base level:
    Manning friction in a rectangular channel of width ``B``."""
    def rhs(xx, h):
        S_f = (SAND.n * Q / (B * h ** (5 / 3.0))) ** 2
        Fr2 = Q ** 2 / (G * B ** 2 * h ** 3)
        return -(S0 - S_f) / (1.0 - Fr2)       # x decreases along the integration
    sol = solve_ivp(lambda s, h: rhs(s, h), [0.0, x_bl - x[0]], [h_bl],
                    t_eval=(x_bl - x)[::-1], rtol=1e-11, atol=1e-12)
    return sol.y[0][::-1]


def test_backwater_curve_matches_the_gradually_varied_flow_equation():
    """An M1 curve behind a water level of three normal depths, in a channel of
    engineered width: the standard-step depths against an independent integration
    of the differential equation, converging at second order in the node spacing."""
    err = []
    for dx in (4e3, 2e3, 1e3):
        rn, solver, hyd, x, x_bl = _reach(dx=dx, water_level=3 * H_N,
                                          engineered=True)
        _, (h, _) = _profile(solver, hyd)
        err.append(np.max(np.abs(h - _ode_depths(x, x_bl, 3 * H_N))))
        assert h[-1] > 2.5 * H_N and h[0] == pytest.approx(H_N, rel=1e-3)
    assert err[2] < 2e-3                              # millimeters on a 20-m depth
    assert err[0] / err[1] > 3.0 and err[1] / err[2] > 3.0   # second order


def test_water_surface_is_continuous_through_a_junction():
    S_eq, QT, QM, BT, BM = 1.5e-4, 6000.0, 12000.0, 1500.0, 3000.0
    xt = np.arange(0.0, 60e3 + 1.0, 2e3)
    xm = np.arange(61e3, 200e3 + 1.0, 2e3)
    x_bl = xm[-1] + 2e3
    zm = S_eq * (x_bl - xm)
    zt = zm[0] + S_eq * (xm[0] - xt)
    rn = build_network(
        [[], [], [0, 1]], [[2], [2], []], x=[xt.copy(), xt.copy(), xm.copy()],
        z=[zt.copy(), zt.copy(), zm.copy()],
        Q=[np.full(xt.size, QT)] * 2 + [np.full(xm.size, QM)],
        B=[np.full(xt.size, BT)] * 2 + [np.full(xm.size, BM)],
        x_bl=x_bl, z_bl=0.0, Q_s_0=float(SAND.sediment_discharge(QT, S_eq)))
    hyd = GraduallyVariedFlow(water_level=25.0)
    solver = FiniteVolumeSolver(rn, SAND, hydraulics=hyd)
    z, (h, eq) = _profile(solver, hyd)
    assert np.max(np.abs(eq["G"])) < 1e-8             # every step equation holds
    eta = z + h
    trib0, trib1, trunk = eta[:xt.size], eta[xt.size:2 * xt.size], eta[2 * xt.size:]
    # both tributaries meet the trunk's first section: the same water surface at
    # their ends, a little above the trunk's (the fall over the 1-km gap)
    assert trib0[-1] == pytest.approx(trib1[-1], abs=1e-9)
    assert 0.0 < trib0[-1] - trunk[0] < 0.5
    assert np.all(np.diff(trunk) < 0) and np.all(np.diff(trib0) < 0)
    assert h[-1] > 20.0                               # the outlet is drowned


# --------------------------------------------------------------------------- #
# The bed and the water surface together
# --------------------------------------------------------------------------- #

def test_first_step_conserves_sediment_with_backwater():
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N)
    z0 = rn.get_segment_field(0, "z").copy()
    dt = 5 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # exactly one step, the first: backward Euler
        solver.evolve(nt=1, dt=dt, tol=1e-9, step_control=False)
    z1 = rn.get_segment_field(0, "z")
    L = np.empty(x.size)
    L[1:-1] = 0.5 * (x[2:] - x[:-2])
    L[0] = x[1] - x[0]
    L[-1] = 0.5 * (x[-1] - x[-2]) + 0.5 * (x_bl - x[-1])
    dV = np.sum((1.0 - SAND.lambda_p) * B * L * (z1 - z0))
    supply, out = solver.boundary_fluxes()
    assert supply == pytest.approx(float(SAND.sediment_discharge_fixed_width(Q, S0, B)))
    assert out < 0.5 * supply                           # the backwater holds it back
    assert dV == pytest.approx(dt * (supply - out), rel=1e-8)


def test_sediment_deposits_in_the_backwater():
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N)
    z0 = rn.get_segment_field(0, "z").copy()
    solver.evolve(nt=3, dt=5 * YR)
    dz = rn.get_segment_field(0, "z") - z0
    # the water level stands 2 normal depths above the normal water surface at base
    # level; the level pool reaches 2 h_n / S0 upstream of it
    reach = 2 * H_N / S0
    in_pool = x > x_bl - reach
    assert np.all(dz > 0)                               # nothing erodes
    # the deposit builds where the flow first slows, at the head of the backwater
    assert dz.max() > 1.0
    assert x_bl - 2 * reach < x[np.argmax(dz)] < x_bl - 0.5 * reach
    assert dz[in_pool].min() > 0.1                      # and sediment reaches the pool
    # far upstream the bed has barely begun to respond (the deposit raises the water
    # surface, and the response works its way upstream)
    assert np.max(dz[x < x_bl - 4 * reach]) < 0.1 * dz.max()


def test_depths_left_on_the_network_are_those_of_the_final_bed():
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N)
    solver.evolve(nt=5, dt=5 * YR, tol=1e-9)
    z = rn.get_segment_field(0, "z")
    h_field = rn.get_segment_field(0, "h")
    fresh = GraduallyVariedFlow(3 * H_N).bind(solver)
    h_fresh, _ = fresh.solve(z, solver._valley_width(z))
    assert np.allclose(h_field, h_fresh, rtol=0, atol=1e-7)
    assert np.allclose(rn.get_segment_field(0, "water_surface"), z + h_field)
    # the last node stands one cell above base level: its water surface is a
    # little above the water level there
    assert 0.0 < rn.get_segment_field(0, "water_surface")[-1] - 3 * H_N < 0.2


def test_steady_state_with_a_normal_outlet_is_the_normal_flow_steady_state():
    S_target = 1.5e-4
    Q_s_0 = float(SAND.sediment_discharge_fixed_width(Q, S_target, B))
    rn, solver, hyd, x, x_bl = _reach(S_bed=1.0e-4, length=200e3, Q_s_0=Q_s_0)
    for _ in range(40):
        solver.evolve(nt=10, dt=3e11)
    st = solver.face_state()
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    assert np.allclose(st["S"], S_target, rtol=1e-5)
    bed_slope = -np.diff(rn.get_segment_field(0, "z")) / np.diff(x)
    assert np.allclose(bed_slope, S_target, rtol=1e-5)
    assert np.allclose(rn.get_segment_field(0, "h"),
                       SAND.flow_depth_fixed_width(Q, S_target, B), rtol=1e-5)


def test_bed_stays_smooth_from_node_to_node():
    """Sediment leaves each cell at the capacity of its own section, which feels
    the depth there. A flux taken from the energy slope between two sections does
    not, and lets the bed grow a node-to-node sawtooth (seen while building this:
    alternating by 7 % of the bed change far upstream of the backwater)."""
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N)
    z0 = rn.get_segment_field(0, "z").copy()
    solver.evolve(nt=3, dt=5 * YR)
    dz = (rn.get_segment_field(0, "z") - z0)[:50]       # far upstream: a smooth rise
    sawtooth = np.abs(dz[2:] - 2 * dz[1:-1] + dz[:-2])
    assert dz.min() > 0.01 and sawtooth.max() < 0.01 * dz.min()


@pytest.mark.parametrize("engineered, most", [(True, 10), (False, 25)])
def test_coupled_newton_converges_without_warnings(engineered, most):
    """One step per call. Quadratic convergence in a channel of engineered width.
    Where sections switch between self-formed and wall-bound the flux has a kink,
    and on this coarse grid the damped iteration takes more steps to cross it (it
    still converges)."""
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N, engineered=engineered)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(6):
            solver.evolve(nt=1, dt=5 * YR, step_control=False)
            assert solver.last_iterations <= most and solver.last_substeps == 1


# --------------------------------------------------------------------------- #
# Step-size control
# --------------------------------------------------------------------------- #

def test_step_control_carries_the_wall_bound_transition_on_a_fine_grid():
    """500-m nodes and 5-yr steps onto a newly raised water level: the place where
    the channel meets its valley walls would cross many cells in one step, and
    single steps do not converge (3 of the first 8 measured). The step is chosen
    from one trial linear solve so that it crosses about one cell."""
    rn, solver, hyd, x, x_bl = _reach(dx=500.0, water_level=3 * H_N)
    t0 = rn.graph.graph.get("t", 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")                  # no step left unconverged
        for _ in range(3):
            solver.evolve(nt=1, dt=5 * YR)
            assert solver.last_substeps > 5 and solver.last_iterations <= 10
    assert rn.graph.graph["t"] - t0 == pytest.approx(3 * 5 * YR)   # dt is honored


def test_single_steps_fail_on_that_fine_grid_without_step_control():
    rn, solver, hyd, x, x_bl = _reach(dx=500.0, water_level=3 * H_N)
    with pytest.warns(RuntimeWarning, match="did not converge"):
        solver.evolve(nt=2, dt=5 * YR, step_control=False)


def test_no_transition_means_no_shortening():
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N, engineered=True)
    solver.evolve(nt=1, dt=5 * YR)
    assert solver.last_substeps == 1


def test_a_step_that_does_not_converge_is_retaken_shorter():
    """An engineered channel (no transition, so no shortening ahead) with too few
    iterations allowed for a 5-yr step: the step is halved until it converges."""
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N, engineered=True)
    with pytest.warns(RuntimeWarning, match="did not converge"):
        solver.evolve(nt=1, dt=5 * YR, max_iter=3, step_control=False)
    rn, solver, hyd, x, x_bl = _reach(water_level=3 * H_N, engineered=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solver.evolve(nt=1, dt=5 * YR, max_iter=3)
    assert solver.last_substeps > 1


def test_steps_grow_by_at_most_ten_percent():
    """Within a dt; the first step of the next dt is at most twice the last of
    the one before (a dt ends in two equal steps, not a remainder)."""
    rn, solver, hyd, x, x_bl = _reach(dx=500.0, water_level=3 * H_N)
    taken = []
    newton = solver._newton_coupled

    def record(z, h, a, Vhist, dt, *args):
        out = newton(z, h, a, Vhist, dt, *args)
        if out[3]:
            taken.append(dt)
        return out

    solver._newton_coupled = record
    solver.evolve(nt=2, dt=5 * YR)
    ratio = np.array(taken[1:]) / np.array(taken[:-1])
    first = np.isclose(np.cumsum(taken), 5 * YR, rtol=1e-12)[:-1]  # next dt starts
    assert len(taken) > 10 and first.sum() == 1
    assert ratio[~first].max() <= 1.1 * (1 + 1e-12) and ratio[first] <= 2.0


# --------------------------------------------------------------------------- #
# The downstream boundary, and the process-level option
# --------------------------------------------------------------------------- #

def test_the_water_level_is_the_networks_and_has_no_default():
    rn, solver, hyd, x, x_bl = _reach(water_level="normal")
    out = rn.outlet_node()
    assert rn.get_node_field(out, "water_surface_bl") == "normal"      # written at binding
    rn.set_water_surface_bl(12.0)                                       # a lake rises
    assert hyd.water_level == 12.0
    hyd.water_level = "normal"
    assert rn.get_node_field(out, "water_surface_bl") == "normal"
    rn.remove_node_field(out, "water_surface_bl")
    with pytest.raises(ValueError, match="set_normal_flow_bl"):        # neither gives it
        FiniteVolumeSolver(rn, solver.closure, hydraulics=GraduallyVariedFlow())


def test_water_level_must_stand_above_the_bed_at_base_level():
    rn, solver, hyd, x, x_bl = _reach(water_level=-1.0)
    with pytest.raises(ValueError, match="not above the bed"):
        _profile(solver, hyd)


def test_process_option_turns_backwater_on():
    def net():
        x = 2000.0 * np.arange(0, 100.0)
        return build_network([[]], [[]], [x], [S0 * (x[-1] + 2000.0 - x)],
                             [Q * np.ones(x.size)], [B * np.ones(x.size)],
                             S0=S0, x_bl=x[-1] + 2000.0, z_bl=0.0)
    kw = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    rn = net()
    proc = SandBed(rn, backwater=True, water_level=3 * H_N, **kw)
    assert isinstance(proc.solver.hydraulics, GraduallyVariedFlow)
    proc.step(5 * YR, nt=2)
    assert rn.get_segment_field(0, "h")[-1] > 2.5 * H_N
    assert SandBed(net(), **kw).solver.hydraulics is None        # off by default
    with pytest.raises(ValueError, match="set_normal_flow_bl"):
        SandBed(net(), backwater=True, **kw)
    with pytest.warns(BackwaterWarning, match="water_level is ignored"):
        SandBed(net(), water_level=3 * H_N, **kw)
    # unconfined: the FiniteVolumeSolver with hydraulics, on the self-formed channel
    with pytest.warns(UserWarning, match="valley_confined=False"):
        free = SandBed(net(), backwater=True, valley_confined=False,
                       water_level=3 * H_N, **kw)
    assert isinstance(free.solver, FiniteVolumeSolver)
    assert isinstance(free.solver.hydraulics, GraduallyVariedFlow)
    assert not free.solver.valley_confined
    with pytest.raises(ValueError, match="floodplain=True puts a floodplain"):
        SandBed(net(), backwater=True, valley_confined=False, floodplain=True,
                water_level=3 * H_N, **kw)
    with pytest.raises(NotImplementedError, match="hydraulic_radius=False"):
        SandBed(net(), backwater=True, valley_confined=False,
                hydraulic_radius=True, water_level=3 * H_N, **kw)
    with pytest.raises(ValueError, match="grain size D"):      # its depth needs D
        GravelBed(net(), backwater=True, valley_confined=False, water_level=3 * H_N)


# --------------------------------------------------------------------------- #
# width_mode with backwater: the backwater solver's own width rule, by name
# --------------------------------------------------------------------------- #

def _process_run(engineered=False, **kw):
    """A sand reach under a backwater (water level 3 normal depths), 3 steps of
    5 yr: the bed, depth and channel width the process leaves on the network.
    Wall-bound upstream, self-formed in the deep water."""
    x = np.arange(0.0, 100e3 + 1.0, 2e3)
    x_bl = x[-1] + 2e3
    rn = build_network([[]], [[]], x=[x], z=[S0 * (x_bl - x)],
                       Q=[np.full(x.size, Q)], B=[np.full(x.size, B)], x_bl=x_bl,
                       z_bl=0.0, Q_s_0=float(SAND.sediment_discharge_fixed_width(
                           Q, S0, B)))
    if engineered:
        rn.set_segment_field(0, "b_engineered", np.full(x.size, B))
    proc = SandBed(rn, D=0.5e-3, n=0.035, tau_crit_bank=6.0, backwater=True,
                   water_level=3 * H_N, **kw)
    proc.step(5 * YR, nt=3)
    return [rn.get_segment_field(0, f).copy() for f in ("z", "h", "b")]


def test_width_mode_capped_with_backwater_is_the_backwater_default():
    capped, default = _process_run(width_mode="capped"), _process_run()
    b = default[2]
    assert (b < B).any() and (b == B).any()        # both regimes on the reach
    for a, d in zip(capped, default):
        assert np.array_equal(a, d)


def test_width_mode_valley_with_backwater_fills_the_valley():
    valley = _process_run(width_mode="valley")
    assert np.all(valley[2] == B)
    for a, e in zip(valley, _process_run(engineered=True)):
        assert np.array_equal(a, e)
    from fluvtree.processes import DiffusionProcess
    closure = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    DiffusionProcess(closure=closure, backwater=True, water_level=3 * H_N,
                     width_mode="valley")
    assert closure.self_formed                     # the caller's closure untouched


def test_width_mode_with_backwater_refuses_what_its_solver_lacks():
    kw = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0, backwater=True,
              water_level=3 * H_N, width_mode="capped")
    with pytest.raises(NotImplementedError, match="no floodplain"):
        SandBed(floodplain=True, **kw)
    with pytest.raises(NotImplementedError, match="no niter"):
        SandBed(niter=3, **kw)
