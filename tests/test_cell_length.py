"""
The cell length of each node, offered by every long-profile solver
(FiniteVolumeSolver.cell_length, DiffusionSolver.cell_length) with one
definition: half the distance to each neighbor, the full ghost half-cell at a
head, the base-level distance at the outlet, and below a confluence the
tributaries' and the cell's own valley-floor area over its own width.

Identity checks: with a width mode, the DiffusionSolver's lengths times the
valley width are the storage areas its face-flux assembly divides by
(``_node_area``); on GRLP's stencil the confluence length is GRLP's land area
over the width; and the three solvers' lengths agree on a Y network whose
tributaries are narrower than the trunk (so the width weighting shows).
"""

import warnings

import numpy as np

import fluvtree as ft
from fluvtree.processes.alluvial import UnconfinedValleyWarning

SAND = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def _y_network():
    """A Y network with uneven spacing: tributaries 300 m wide, trunk 400 m."""
    x = [np.array([0.0, 900.0, 2000.0, 3000.0]), np.array([0.0, 1000.0, 2100.0, 3000.0]),
         np.array([4000.0, 5200.0, 6000.0, 7000.0])]
    z = [np.array([1.32, 1.12, 0.94, 0.78]), np.array([1.30, 1.10, 0.93, 0.77]),
         np.array([0.60, 0.45, 0.30, 0.15])]
    return ft.RiverNetwork.from_arrays(
        [[], [], [0, 1]], [[2], [2], []], x=x, z=z,
        Q=[np.full(4, 50.0), np.full(4, 50.0), np.full(4, 100.0)],
        B=[np.full(4, 300.0), np.full(4, 300.0), np.full(4, 400.0)],
        x_bl=8500.0, z_bl=0.0, S0=2.0e-4)


def _solver(**kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UnconfinedValleyWarning)
        process = ft.SandBed(**SAND, **kwargs)
    ft.FluvTree(_y_network(), [process])
    return process.solver


def test_hand_computed():
    """By hand: a head cell takes one spacing above (the ghost) and half the
    next (900 m, 1000 m); a tributary's last cell half its last spacing and
    half the 1000 m gap (1000 m, 950 m); the confluence cell (node 8) is
    (2 tributaries x half gap 500 m x 300 m + half its own 1200 m x 400 m) /
    400 m = 1350 m; the outlet takes half its last spacing and half the
    1500 m to base level (1250 m)."""
    L = _solver().cell_length
    expected = np.array([900.0, 1000.0, 1050.0, 1000.0,
                         1000.0, 1050.0, 1000.0, 950.0,
                         (500.0 * 300.0 + 500.0 * 300.0 + 600.0 * 400.0) / 400.0,
                         1000.0, 900.0, 1250.0])
    assert np.allclose(L, expected, rtol=1e-14, atol=0)


def test_diffusion_solver_width_mode_is_its_storage():
    """With a width mode, cell length x valley width is the storage area the
    face-flux assembly divides by."""
    solver = _solver(width_mode="valley")
    B = np.concatenate(solver.B)
    assert np.allclose(solver.cell_length * B, solver._node_area,
                       rtol=1e-15, atol=0)


def test_grlp_stencil_confluence_is_its_land_area():
    """On GRLP's stencil, the confluence length is GRLP's land area over the
    trunk's first width."""
    solver = _solver(valley_confined=False)
    assert solver.width_mode is None
    trunk = solver._segs.index(2)
    g0 = solver._starts[trunk]
    assert solver.cell_length[g0] * solver.B[trunk][0] == \
        solver._land_area[trunk]


def test_three_solvers_agree():
    """The FiniteVolumeSolver, the DiffusionSolver of GRLP's stencil and the
    DiffusionSolver with a width mode give the same lengths."""
    fv = _solver().cell_length
    for kwargs in (dict(valley_confined=False), dict(width_mode="valley")):
        assert np.allclose(_solver(**kwargs).cell_length, fv, rtol=1e-14, atol=0)
