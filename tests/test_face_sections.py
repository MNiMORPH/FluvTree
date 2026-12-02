"""
The face-section rule with the centered energy slope, an option of the solver
since 2026-12-02 (``_face_rule = "section"``, ``_energy_form = "centered"``; the
default is the standard step with the three-cell face, tests/test_three_cell_face.py):
sediment crosses the face between two cells at the capacity of the section there
(``EvolvingChannelSolver._faces``; AW, 2026-11-28).

The state of a cell is that of its center, and the channel changes continuously
from one center to the next: the face has the mean bank height and channel width of
its two cells, the energy slope of the reach between them (the drop of the energy
line from the one center to the other over their distance), and the flow depth at
which that section carries the discharge at that slope. The energy slope of a center
is likewise the drop of the energy line from the node above it to the node below.
"""

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

from test_dynamic_against_base import RIVERS, YR, net, k_w_for_widening_time


def _sand_solver(Xi=1.0):
    r = RIVERS["sand"]
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=Xi,
                              k_w=k_w_for_widening_time(r, 1e-6))
    s._energy_form, s._face_rule = "centered", "section"
    return s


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
    faces, _ = s._faces(s.h, H, s.b, sec, s._face_slope(s.z_t, sec))
    for key in ("Qc", "Qf", "phi"):
        np.testing.assert_allclose(faces[key], sec[key], rtol=1e-10, atol=1e-14)


def test_a_face_has_the_mean_shape_and_carries_the_discharge_at_the_slope_given():
    """Read: the sections at the faces. Expected, from the section of mean bank
    height and width alone: its loads at the depth at which its conveyance times
    the root of the slope given for the face is the discharge."""
    s = _sand_solver()
    h, H, b = _uneven_state(s)
    sec = s._section(h, H, b)
    i, dn = s._inn, s._down[s._inn]
    S = 1.5e-4 * (1.0 + 0.3 * np.sin(1.1 * i))             # any slopes, set by hand
    faces, _ = s._faces(h, H, b, sec, S)
    Hf, bf = 0.5 * (H[i] + H[dn]), 0.5 * (b[i] + b[dn])
    Bf, Q = 0.5 * (s._Bn[i] + s._Bn[dn]), s._Qn[i]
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
    faces, _ = s._faces(h, H, b, sec, sec["S"][s._inn])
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


def test_energy_slopes_are_drops_of_the_energy_line_at_faces_and_at_centers():
    """After a step that has bent the profile (sand river, supply doubled, Xi = 1,
    one step of 5 yr). Read: the energy line at the centers (thalweg plus specific
    energy) and the friction slope of every center's own section. Expected: the
    slope given to a face is the drop of the energy line between its two centers
    over their distance; the friction slope of a center between two others is the
    drop from the one above to the one below over that distance; that of the head,
    which has no node above, is the slope of the face below it. The slopes of the
    faces on either side of a center differ, so the centered slope is neither."""
    s = _sand_solver()
    s.evolve(1, 5 * YR)
    assert s.last_substeps == 1
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    level = s.z_t + sec["E"]
    L = s._Ldown
    S_face = s._face_slope(s.z_t, sec)                     # faces below nodes 0..n-2
    np.testing.assert_allclose(S_face, (level[:-1] - level[1:]) / L[:-1], rtol=1e-12)
    centered = (level[:-2] - level[2:]) / (L[:-2] + L[1:-1])
    np.testing.assert_allclose(sec["S"][1:-1], centered, rtol=1e-7)
    np.testing.assert_allclose(sec["S"][0], S_face[0], rtol=1e-7)
    assert abs(S_face[1] / S_face[0] - 1) > 1e-3           # the profile is bent
