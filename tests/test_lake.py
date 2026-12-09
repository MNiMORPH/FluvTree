"""
A lake under normal flow (fluvtree.lake): the river grades to the lake level,
a lake cell passes nothing until it has filled to it, and the level is the bed
of the outlet node.

What each test reads is the quantity the mechanism sets:
- conservation: the change in stored sediment volume of every cell over a
  backward-Euler step, from the grid alone, against the fluxes on its faces at
  the end of the step (the lake rule changes face fluxes alone);
- the delta front: the flux on the face below every lake cell, and the number
  of lake nodes from step to step;
- the level: the face fluxes as the solve takes them, with the level at the
  outlet's bed at the end of the step (a level held from the step's start
  breaks the balance of the cell at the delta front);
- across a confluence: which nodes of both tributaries are in the lake, and
  the flux below them;
- no lake: the bed, against a run without the Lake, bit for bit;
- the Jacobian: against finite differences of the residual, the column of the
  outlet node included.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network, GravelBed
from fluvtree.closures.gravel import GravelClosure

YR = 3.15576e7
D, QW, BV = 0.005, 100.0, 1000.0
N, DX, S = 40, 250.0, 1.0e-3
X = DX * np.arange(N)
X_BL = N * DX


def _supply(S_=S):
    return float(GravelClosure(D=D, hydraulic_radius=False)
                 .sediment_discharge_fixed_width(QW, S_, 50.0, 1.0))


def _reach(sill=30, top=20, depth=4.0, floor_slope=0.0, z_bl=0.0, lake=True,
           **kw):
    """One river on a slope S, a lake from node ``top`` to the sill (node
    ``sill``) ``depth`` below the sill crest, its floor falling downstream at
    ``floor_slope``."""
    z = S * (X_BL - X) + z_bl
    L = z[sill]
    i = np.arange(top, sill)
    z[top:sill] = L - depth - floor_slope * DX * (i - top)
    rn = build_network([[]], [[]], x=[X.copy()], z=[z], Q=[np.full(N, QW)],
                       B=[np.full(N, BV)], x_bl=X_BL, z_bl=z_bl, Q_s_0=_supply())
    if lake:
        rn.add_lake((0, sill))
    return rn, GravelBed(rn, D=D, **kw)


def _flux_below(process):
    """The sediment flux on the face below every node, in node order."""
    st = process.solver.face_state()
    out = np.empty(st["Q_s"].size)
    out[st["upstream_node"]] = st["Q_s"]
    return out


def _per_cell_imbalance(process, z0, z1, dt):
    """Per cell: stored-volume change over a backward-Euler step minus dt times
    (flux in - flux out), the fluxes on the faces at the end of the step
    (heads: the supply)."""
    sol = process.solver
    F = sol._network_fluxes(z1)
    net = sol._net_outflow(F)
    dV = (1.0 - sol.lambda_p) * np.concatenate(sol.B) * sol.cell_length * (z1 - z0)
    return dV + dt * net, np.abs(dt * F).max()


def test_lake_conserves_sediment_cell_by_cell():
    rn, p = _reach(floor_slope=1e-3)
    z0 = rn.get_segment_field(0, "z").copy()
    dt = 2 * YR
    p.solver.evolve(nt=1, dt=dt, tol=1e-10)                # first step: Euler
    z1 = rn.get_segment_field(0, "z").copy()
    imb, scale = _per_cell_imbalance(p, z0, z1, dt)
    assert np.abs(imb).max() < 1e-8 * scale
    q_in, q_out = p.solver.boundary_fluxes()
    dV = np.sum((1.0 - p.solver.lambda_p) * BV * p.solver.cell_length * (z1 - z0))
    assert dV == pytest.approx(dt * (q_in - q_out), rel=1e-9)


def test_lake_cell_passes_nothing_until_filled_and_the_delta_advances_cell_by_cell():
    # the sill is the last node, held at base level: it neither cuts nor fills
    sill = N - 1
    rn, p = _reach(sill=sill, top=N - 13, floor_slope=2e-3, z_bl=0.0)
    rn.set_z_bl(float(rn.get_segment_field(0, "z")[sill]))
    L = rn.get_segment_field(0, "z")[sill]
    counts = [int(np.sum(rn.get_segment_field(0, "z") < L))]
    for _ in range(50):
        p.step(dt=2 * YR)
        z = rn.get_segment_field(0, "z")
        lake = np.isfinite(rn.get_segment_field(0, "lake_level"))
        assert np.array_equal(lake[:sill], z[:sill] < L)
        assert np.all(_flux_below(p)[lake] == 0.0)        # a lake cell passes nothing
        counts.append(int(lake.sum()))
    counts = np.array(counts)
    assert counts[0] == 12 and counts[-1] <= 5              # the delta advanced
    steps = np.diff(counts)
    assert np.all(steps <= 0) and np.all(steps >= -1)      # one cell at a time


def test_lake_level_follows_an_eroding_gravel_sill():
    # base level below the river: the sill (node 30) cuts down while the lake fills
    rn, p = _reach(sill=30, z_bl=-3.0)
    z0 = rn.get_segment_field(0, "z").copy()
    dt = 2 * YR
    p.solver.evolve(nt=1, dt=dt, tol=1e-10)
    z1 = rn.get_segment_field(0, "z").copy()
    assert z1[30] < z0[30] - 0.05                          # the sill was cut
    level = rn.get_segment_field(0, "lake_level")
    assert np.all(level[np.isfinite(level)] == z1[30])     # the level is its bed
    # the solve took the level at the sill's bed at the end of the step
    imb, scale = _per_cell_imbalance(p, z0, z1, dt)
    assert np.abs(imb).max() < 1e-8 * scale


def _confluence():
    """Two tributaries (0, 1) into a trunk (2), a lake over the lower parts of
    both and the upper trunk, sill on the trunk."""
    n = 20
    xt = DX * np.arange(n)
    xm = xt[-1] + DX + DX * np.arange(n)
    x_bl = xm[-1] + DX
    zm = S * (x_bl - xm)
    zt = zm[0] + S * (xm[0] - xt)
    sill = 8
    L = zm[sill]
    zm[:sill] = L - 3.0
    zt0, zt1 = zt.copy(), zt.copy()
    zt0[-6:] = L - 3.0
    zt1[-4:] = L - 3.0
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[xt, xt.copy(), xm],
                       z=[zt0, zt1, zm], Q=[np.full(n, QW)] * 2 + [np.full(n, 2 * QW)],
                       B=[np.full(n, BV)] * 3, x_bl=x_bl, z_bl=0.0, Q_s_0=_supply())
    rn.add_lake((2, sill))
    return rn, sill


def test_a_lake_spanning_a_confluence_takes_deltas_from_both_tributaries():
    rn, sill = _confluence()
    p = GravelBed(rn, D=D)
    z_start = [rn.get_segment_field(s, "z").copy() for s in range(3)]
    p.step(dt=1 * YR)
    level = [rn.get_segment_field(s, "lake_level") for s in range(3)]
    assert np.isfinite(level[0][-5:]).all() and np.isfinite(level[1][-3:]).all()
    assert np.isfinite(level[2][:sill]).all()
    lake = np.isfinite(np.concatenate(level))
    assert np.all(_flux_below(p)[lake] == 0.0)
    for _ in range(9):
        p.step(dt=1 * YR)
    for s, front in ((0, -6), (1, -4)):                    # each delta front rose
        z = rn.get_segment_field(s, "z")
        assert z[front] - z_start[s][front] > 1.0


def test_an_empty_lake_leaves_the_run_bit_identical():
    # a uniform slope: nothing upstream of the outlet node is below it
    runs = []
    for with_lake in (False, True):
        z = S * (X_BL - X)
        rn = build_network([[]], [[]], x=[X.copy()], z=[z], Q=[np.full(N, QW)],
                           B=[np.full(N, BV)], x_bl=X_BL, z_bl=0.0,
                           Q_s_0=2 * _supply())
        if with_lake:
            rn.add_lake((0, 25))
        p = GravelBed(rn, D=D)
        p.step(dt=5 * YR, nt=4)
        runs.append(rn.get_segment_field(0, "z").copy())
    assert np.array_equal(runs[0], runs[1])
    assert not np.array_equal(runs[0], S * (X_BL - X))     # the bed moved


def test_jacobian_with_a_lake_matches_finite_differences():
    rn, p = _reach(floor_slope=1e-3, z_bl=-3.0)
    sol = p.solver
    z = rn.get_segment_field(0, "z").copy()
    L = z[30]
    z[21] = L + 0.4 * sol.lake_band               # a lake node inside the band
    z[20] = L - 0.3 * sol.lake_band
    sol._set_lakes(z)
    assert sol._lake_face_sill is not None and (sol._lake_face_sill == 30).sum() > 5
    dt, a = YR, 1.0
    Vhist = sol._stored_volume(z)
    zero = lambda z: np.zeros_like(z)
    J = sol._jacobian(z, a, dt)[0].toarray()
    Jfd = np.empty_like(J)
    for j in range(z.size):
        h = 1e-6
        zp, zm = z.copy(), z.copy()
        zp[j] += h
        zm[j] -= h
        Jfd[:, j] = (sol._residual(zp, a, Vhist, dt, zero)
                     - sol._residual(zm, a, Vhist, dt, zero)) / (2 * h)
    assert np.abs(J[:, 30]).max() > 0
    assert np.abs(Jfd[:, 30] - J[:, 30]).max() < 1e-4 * np.abs(Jfd).max()
    assert np.abs(Jfd - J).max() < 1e-4 * np.abs(Jfd).max()


def test_unconfined_grlp_with_a_lake_runs_on_the_finite_volume_solver():
    from fluvtree.solvers import FiniteVolumeSolver
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rn, p = _reach(valley_confined=False)
    assert isinstance(p.solver, FiniteVolumeSolver)
    p.step(dt=1 * YR, nt=3)
    assert np.isfinite(rn.get_segment_field(0, "lake_level")).sum() > 0


def test_a_lake_with_backwater_is_refused():
    rn, p = _reach(backwater=True, water_level="normal")
    with pytest.raises(NotImplementedError, match="normal flow"):
        p.step(dt=1 * YR)
