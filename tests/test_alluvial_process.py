"""
The physics-named processes drive the in-tree engine through the graph.

  1. GravelBed (in-tree diffusion solver) reproduces GRLP (external grlp)
     to machine precision -- same physics, one engine now lives in FluvTree.
  2. SandBed reproduces stable SRLP end-to-end (graph -> process -> engine).
  3. The Scheduler one-liner runs a sand-bed network (the boxed flow, collapsed).
"""

import importlib.util
import os
import warnings

import numpy as np
import pytest

from fluvtree import RiverNetwork, Scheduler
from fluvtree.processes import GravelBed, SandBed, build_network
from fluvtree.processes.alluvial import UnconfinedValleyWarning


_D = 2000.0

MULTI = dict(
    up=[[], [], [], [], [0, 1], [4, 2], [5, 3]],
    down=[[4], [4], [5], [6], [5], [6], []],
    x=[_D * np.arange(1, 5.0)] * 4
      + [_D * np.arange(5, 9.0), _D * np.arange(9, 13.0), _D * np.arange(13, 17.0)],
    Q=[5 * np.ones(4)] * 4 + [10 * np.ones(4), 15 * np.ones(4), 20 * np.ones(4)],
    x_bl=_D * 17,
)


def _gravel_rn():
    return build_network(
        MULTI["up"], MULTI["down"], MULTI["x"],
        [np.zeros(len(xi)) for xi in MULTI["x"]], MULTI["Q"],
        [100.0 * np.ones(len(xi)) for xi in MULTI["x"]],
        S0=0.015, x_bl=MULTI["x_bl"], z_bl=0.0)


def test_gravel_process_matches_external_grlp_process():
    pytest.importorskip("grlp")
    from fluvtree.processes import GRLP

    # Both run GRLP's default scheme -- BDF2 -- with the same fixed Picard count.
    # Advance in a single nt=6 call so GRLP's two-level history engages (it resets
    # per evolve call; our solver persists history across calls but a fresh solver
    # self-starts its first step identically). This is a genuine transient (the
    # network starts off its steady state), so it actually exercises BDF2.
    def _bdf2(g):
        g.set_time_integration(2)
        g.set_niter(3)

    rn_ext, rn_in = _gravel_rn(), _gravel_rn()
    p_ext = GRLP(rn_ext, configure=_bdf2)
    p_in = GravelBed(rn_in, niter=3, valley_confined=False)   # BDF2 is the default
    p_ext.step(3.15e10, nt=6)
    p_in.step(3.15e10, nt=6)
    for s in rn_in.segment_ids:
        assert np.allclose(rn_ext.get_segment_field(s, "z"),
                           rn_in.get_segment_field(s, "z"), rtol=0, atol=1e-9)


def _load_srlp():
    path = os.path.expanduser("~/models/SRLP/srlp/srlp.py")
    if not os.path.exists(path):
        pytest.skip("SRLP checkout not present")
    spec = importlib.util.spec_from_file_location("srlp", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_sand_process_reproduces_srlp():
    srlp = _load_srlp()
    S0, Bmax, P_xB = 0.003, 250.0, 0.2
    lp = srlp.LongProfile()
    lp.set_niter(3)
    lp.set_D(1e-3); lp.set_Mannings_roughness(0.02)
    lp.set_Darcy_Weisbach_friction(0.1); lp.set_tau_crit_bank(2)
    lp.basic_constants(); lp.sediment_lumped_constants(); lp.set_hydrologic_constants()
    lp.set_x(dx=500, nx=180, x0=10e3); lp.set_z(S0=-S0, z1=0); lp.set_A(k_xA=1.0)
    lp.set_Q(k_xQ=1.433776163432246e-05, P_xQ=7 / 4.0 * 0.7)
    lp.set_B(k_xB=Bmax / np.max(lp.x ** P_xB), P_xB=P_xB); lp.set_z_bl(0)
    Qs0 = lp.k_Qs * lp.Q[0] * S0 ** (5 / 6.0)
    lp.set_Qs_input_upstream(Qs0); lp.set_uplift_rate(0)
    lp.evolve_threshold_width_river(20, 1e14)
    z_srlp, x, Q, B = lp.z.copy(), lp.x.copy(), lp.Q.copy(), lp.B.copy()

    x_bl = x[-1] + (x[-1] - x[-2])
    rn = build_network(
        [[]], [[]], [x], [S0 * (x_bl - x)], [Q], [B],   # sloped IC
        x_bl=x_bl, z_bl=0.0, Q_s_0=Qs0)                 # flux boundary, as SRLP
    proc = SandBed(rn, D=1e-3, n=0.02, tau_crit_bank=2, valley_confined=False)
    proc.step(1e13, nt=200)

    relief = z_srlp.max() - z_srlp.min()
    assert np.max(np.abs(rn.get_segment_field(0, "z") - z_srlp)) / relief < 1e-3


def test_scheduler_one_liner_runs_sand_network():
    # the boxed flow, collapsed: build graph -> Scheduler([SandBed]).run()
    up, down = [[], [], [0, 1]], [[2], [2], []]
    x = [_D * np.arange(1, 5.0), _D * np.arange(1, 5.0), _D * np.arange(5, 9.0)]
    Q = [5 * np.ones(4), 5 * np.ones(4), 10 * np.ones(4)]
    B = [200.0 * np.ones(4)] * 3
    S0, x_bl = 1e-3, _D * 9
    z = [S0 * (x_bl - xi) for xi in x]                  # sloped IC (sand)

    rn = build_network(up, down, x, z, Q, B, S0=S0, x_bl=x_bl, z_bl=0.0)
    Scheduler(rn, [SandBed(rn, D=1e-3, n=0.02, tau_crit_bank=2,
                           valley_confined=False)]).run(nt=300, dt=3e10)

    for s in rn.segment_ids:
        zs = rn.get_segment_field(s, "z")
        assert np.all(np.isfinite(zs))
        assert np.all(np.diff(zs) < 0)                  # descends downstream
    assert rn.graph.graph["t"] == pytest.approx(300 * 3e10)


# --------------------------------------------------------------------------- #
# valley_confined: the river honors its valley width unless told otherwise
# --------------------------------------------------------------------------- #

def _narrow_sand_valley():
    x = 2000.0 * np.arange(0, 60.0)
    return build_network([[]], [[]], [x], [1.5e-4 * (x[-1] + 2000.0 - x)],
                         [12000.0 * np.ones(x.size)], [1500.0 * np.ones(x.size)],
                         S0=1.5e-4, x_bl=x[-1] + 2000.0, z_bl=0.0)


_SAND = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def test_processes_are_confined_by_the_valley_by_default():
    from fluvtree.solvers import FiniteVolumeSolver
    rn = _narrow_sand_valley()
    proc = SandBed(rn, **_SAND)
    assert proc.valley_confined and isinstance(proc.solver, FiniteVolumeSolver)
    proc.step(3e9, nt=3)
    # the self-formed width at this slope is wider than the 1500 m valley
    assert proc.closure.channel_width(12000.0, 1.5e-4) > 1500.0
    assert np.all(rn.get_segment_field(0, "b") <= 1500.0)
    assert rn.get_segment_field(0, "wall_bound").all()


def test_unconfined_warns_and_uses_the_self_formed_geometry():
    from fluvtree.processes.alluvial import UnconfinedValleyWarning
    from fluvtree.solvers import DiffusionSolver
    with pytest.warns(UnconfinedValleyWarning) as record:
        proc = SandBed(_narrow_sand_valley(), valley_confined=False, **_SAND)
    assert len(record) == 1
    message = str(record[0].message)
    assert "self-formed river hydraulic geometry" in message
    assert "even where it exceeds the valley width" in message
    assert "No check will be made" in message
    assert isinstance(proc.solver, DiffusionSolver)


def test_confined_does_not_warn():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        SandBed(_narrow_sand_valley(), **_SAND)


def test_confined_gravel_needs_a_grain_size():
    with pytest.raises(ValueError, match="grain size D.*valley_confined=False"):
        GravelBed()
    GravelBed(D=0.05)                                   # with D: fine
    GravelBed(valley_confined=False)                    # unconfined: D optional


def test_picard_count_and_attrition_are_unconfined_only():
    with pytest.raises(ValueError, match="niter"):
        GravelBed(D=0.05, niter=3)
    with pytest.raises(NotImplementedError, match="gravel attrition"):
        GravelBed(D=0.05, gravel_attrition=0.01)


# --------------------------------------------------------------------------- #
# hydraulic_radius: on for a river confined by its valley
# --------------------------------------------------------------------------- #

def test_hydraulic_radius_is_on_when_confined_and_off_for_grlp_and_srlp():
    assert SandBed(**_SAND).closure.hydraulic_radius
    assert GravelBed(D=0.05).closure.hydraulic_radius
    assert not SandBed(valley_confined=False, **_SAND).closure.hydraulic_radius
    assert not GravelBed(valley_confined=False).closure.hydraulic_radius
    assert not SandBed(hydraulic_radius=False, **_SAND).closure.hydraulic_radius
    # GRLP and SRLP on the hydraulic radius: Newton on the FiniteVolumeSolver
    p = SandBed(valley_confined=False, hydraulic_radius=True, **_SAND)
    assert p.closure.hydraulic_radius and p._unconfined_rh
    with pytest.raises(NotImplementedError, match="niter"):
        SandBed(valley_confined=False, hydraulic_radius=True, niter=3, **_SAND)
    # with backwater it is off for now, and asking for both says why
    assert not SandBed(backwater=True, water_level="normal",
                       **_SAND).closure.hydraulic_radius
    # (a single self-formed channel has no width to inherit below the discharge
    # floor; a channel with a floodplain has, and takes the hydraulic radius)
    with pytest.raises(NotImplementedError, match="floodplain=True"):
        SandBed(backwater=True, water_level="normal", hydraulic_radius=True, **_SAND)
    assert SandBed(backwater=True, floodplain=True, water_level="normal",
                   **_SAND).closure.hydraulic_radius


def test_wall_bound_steady_slope_follows_the_hydraulic_radius_law():
    """A deep, narrow wall-bound sand river: with the hydraulic radius the walls
    slow the flow, and the same supply needs a steeper slope than the wide-channel
    law gives. The steady slope inverts the closure's own fixed-width law."""
    from scipy.optimize import brentq
    from fluvtree.closures.sand import SandClosure
    Q, B, S_wide = 12000.0, 300.0, 1.5e-4
    wide, rh = SandClosure(**_SAND), SandClosure(hydraulic_radius=True, **_SAND)
    Q_s_0 = float(wide.sediment_discharge_fixed_width(Q, S_wide, B))
    S_rh = brentq(lambda S: rh.sediment_discharge_fixed_width(Q, S, B) - Q_s_0,
                  0.5 * S_wide, 5 * S_wide)
    assert S_rh > 1.05 * S_wide                          # a real difference here
    x = 2000.0 * np.arange(0, 60.0)
    rn = build_network([[]], [[]], [x], [S_wide * (x[-1] + 2000.0 - x)],
                       [Q * np.ones(x.size)], [B * np.ones(x.size)],
                       x_bl=x[-1] + 2000.0, z_bl=0.0, Q_s_0=Q_s_0)
    proc = SandBed(rn, **_SAND)
    for _ in range(40):
        proc.step(3e10, nt=10)
    slope = -np.diff(rn.get_segment_field(0, "z")) / np.diff(x)
    assert rn.get_segment_field(0, "wall_bound").all()
    assert np.allclose(slope, S_rh, rtol=1e-5)


@pytest.mark.parametrize("kind", ["gravel", "sand"])
def test_grlp_and_srlp_on_the_hydraulic_radius_reach_their_own_steady_slope(kind):
    """Unconfined, on the hydraulic radius: the steady reach carries the head's
    supply, so the closure's flux at the slope the solver reaches is that supply
    (an identity between the solver and the closure); and the slope is not that
    of the depth form."""
    x = np.arange(0.0, 50e3 + 1, 1e3)
    Q, Q_s_0, S0 = 300.0, 1e-2, (5e-3 if kind == "gravel" else 2e-4)
    slopes = {}
    for rh in (False, True):
        rn = build_network([[]], [[]], x=[x.copy()], z=[S0 * (51e3 - x)],
                           Q=[np.full(x.size, Q)], B=[np.full(x.size, 1e4)],
                           x_bl=51e3, z_bl=0.0, Q_s_0=Q_s_0)
        kw = dict(D=0.02) if kind == "gravel" else _SAND
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UnconfinedValleyWarning)
            p = (GravelBed if kind == "gravel" else SandBed)(
                rn, valley_confined=False, hydraulic_radius=rh, **kw)
        p.step(2e4 * 3.15576e7, nt=400)
        z = rn.get_segment_field(rn.segment_ids[0], "z")
        slopes[rh] = (z[24] - z[26]) / 2e3
        if rh:
            assert abs(p.closure.sediment_discharge(Q, slopes[rh]) / Q_s_0 - 1) < 1e-6
    assert abs(slopes[True] / slopes[False] - 1) > 5e-3
