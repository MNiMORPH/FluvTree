"""
Sediment crosses the face between two cells at the capacity of the section there
(``EvolvingChannelSolver._faces``; AW, 2026-11-28).

The state of a cell is that of its center, and the channel changes continuously
from one center to the next: the face has the mean bank height and channel width of
its two cells, the friction slope of the reach between them, and the flow depth at
which that section carries the discharge at that slope.
"""

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

from test_dynamic_against_base import RIVERS, YR, net, k_w_for_widening_time


def _sand_solver(Xi=1.0):
    r = RIVERS["sand"]
    return EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=Xi,
                                 k_w=k_w_for_widening_time(r, 1e-6))


def _uneven_state(s):
    """Depths, bank heights and widths that differ from cell to cell (set by hand;
    they need not satisfy the equations)."""
    k = np.arange(s._n)
    h = s.h * (1.0 + 0.2 * np.sin(0.7 * k))
    H = h * (0.75 + 0.2 * np.sin(0.9 * k))
    b = s.b * (1.0 + 0.3 * np.cos(1.3 * k))
    return h, H, b


def test_the_face_of_two_like_cells_is_their_section():
    """Read: the two loads and the floodplain's share of the water at the faces.
    Expected: those of the centers, where every cell is the same."""
    s = _sand_solver()
    H = s.z_f - s.z_t
    sec = s._section(s.h, H, s.b)
    faces, _ = s._faces(s.h, H, s.b, sec)
    for key in ("Qc", "Qf", "phi"):
        np.testing.assert_allclose(faces[key], sec[key], rtol=1e-10, atol=1e-14)


def test_a_face_has_the_mean_shape_and_carries_the_discharge_at_the_slope_of_its_reach():
    """Read: the sections at the faces. Expected, from the section of mean bank
    height and width alone: its loads at the depth at which its conveyance times
    the root of the reach's friction slope is the discharge."""
    s = _sand_solver()
    h, H, b = _uneven_state(s)
    sec = s._section(h, H, b)
    faces, _ = s._faces(h, H, b, sec)
    i, dn = s._inn, s._down[s._inn]
    Hf, bf = 0.5 * (H[i] + H[dn]), 0.5 * (b[i] + b[dn])
    Bf, Q, S = 0.5 * (s._Bn[i] + s._Bn[dn]), s._Qn[i], sec["S"][i]
    hf = s._face_depth(Hf, bf, Bf, Q, S, 0.5 * (h[i] + h[dn]))
    flow = s._flow(hf, Hf, bf, Q, Bf)
    np.testing.assert_allclose((flow[4] + flow[7]) * np.sqrt(S), Q, rtol=1e-10)
    own = s._section(hf, Hf, bf, Q, Bf)
    for key in ("Qc", "Qf", "phi"):
        np.testing.assert_allclose(faces[key][i], own[key], rtol=1e-10, atol=1e-14)
    assert np.max(np.abs(faces["Qc"][i] / sec["Qc"][i] - 1)) > 0.05   # not the center's


def test_what_leaves_a_cell_is_what_arrives_in_the_next():
    """Read: the bed material arriving in each cell. Expected: the two loads of the
    face above it; and the supply at the head."""
    s = _sand_solver()
    h, H, b = _uneven_state(s)
    sec = s._section(h, H, b)
    faces, _ = s._faces(h, H, b, sec)
    a = s._arriving(faces, sec["share"])
    inner = s._inner
    fu, fd = s._fu[inner], s._fd[inner]
    np.testing.assert_allclose(a["Q_in"][fd], (faces["Qc"] + faces["Qf"])[fu], rtol=1e-12)
    head = np.flatnonzero(s._supply > 0)
    np.testing.assert_allclose(a["Q_in"][head], s._supply[head], rtol=1e-12)


def test_weak_exchange_under_doubled_supply_fills_no_cell_and_leaves_no_alternation():
    """The sand river at Xi = 0.1 with its supply doubled, 12 steps of a year. With
    the sediment of a face taken from the cell above it alone, cells filled to the
    notch from 4.5 yr on, every second one (docs/analysis-stage3-closing/
    fill_steepen_reopen_sand_0.1.txt). With the section of the face, none fills,
    and the bank height falls or rises along the reach without changing direction
    from cell to cell."""
    s = _sand_solver(Xi=0.1)
    for _ in range(12):
        s.evolve(1, YR)
        assert s.last_substeps == 1
    H = s.z_f - s.z_t
    assert np.all(H > 0.3 * s.h)
    turns = np.diff(np.sign(np.diff((H / s.h)[:60])))
    assert np.count_nonzero(turns) <= 2
