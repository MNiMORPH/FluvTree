"""
The three-cell face (``_face_rule = "law"``, the default): what the transport
law is a function of is carried to the face below a cell from the cell above,
the cell itself and the cell below, and the law is applied there. (An older
form that carried the loads themselves, "upwind2", could give a negative load
and was removed on 2026-12-05.) With the standard step for the energy line
(``_energy_form = "step"``), the two cells' mean at the face leaves the channel's
shape to the energy equation alone once the banks respond within a step, and
the Jacobian is then close to singular (docs/CHECKLIST-gravel-river.md, log of
2026-12-02); a face weighted towards the cells above holds that shape through
the storage equations.
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs",
                                "analysis-stage2-benchmark"))
from rivers import RIVERS, YR, net, k_w_for_widening_time    # noqa: E402

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402


def _sand(Xi=0.1, banks=0.07, **options):
    """The sand test river, its supply doubled, with the trial options set."""
    r = RIVERS["sand"]
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=Xi,
                              k_w=k_w_for_widening_time(r, banks))
    for name, value in options.items():
        setattr(s, name, value)
    return s


def _uneven(s):
    """A state with every cell different: thalweg, floodplain and depth moved by
    smooth waves of unlike lengths (a few centimeters)."""
    k = np.arange(s._n)
    s.z_t = s.z_t + 0.05 * np.sin(0.7 * k)
    s.z_f = s.z_f + 0.03 * np.cos(0.4 * k)
    s.h = s.h * (1.0 + 0.02 * np.sin(1.3 * k + 1.0))


def _system(s, dt, jacobian=True):
    n = s._n
    s._closed = np.zeros(n, bool)
    s._closed_fixed = s._closed.copy()
    old = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
    res, _, J = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(),
                           old, dt, jacobian)
    return res, (J.toarray() if jacobian else None)


def test_the_jacobian_of_the_three_cell_face_matches_differences():
    """kappa = -1 and kappa = 0, on an uneven state, step 0.25 yr: every block of
    the Jacobian against central differences, as closely as the default's does
    (2e-3 of the block's largest entry)."""
    for kappa in (-1.0, 0.0):
        s = _sand(_energy_form="step", _face_rule="law", _face_kappa=kappa)
        _uneven(s)
        n, dt = s._n, 0.25 * YR
        _, J = _system(s, dt)
        old = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
        u0 = np.concatenate([s.z_t, s.z_f, s.h])

        def F(u):
            return s._reduced(u[:n].copy(), u[n:2 * n].copy(), u[2 * n:].copy(),
                              s.b.copy(), old, dt, False)[0]
        D = np.zeros_like(J)
        for k in range(3 * n):
            e = 1e-6 * (abs(u0[k]) if k >= 2 * n else 1.0)
            up, um = u0.copy(), u0.copy()
            up[k] += e
            um[k] -= e
            D[:, k] = (F(up) - F(um)) / (2.0 * e)
        for row in range(3):
            for col in range(3):
                blk = (slice(row * n, (row + 1) * n), slice(col * n, (col + 1) * n))
                scale = np.max(np.abs(J[blk]))
                if scale > 0:
                    assert np.max(np.abs(J[blk] - D[blk])) < 2e-3 * scale, (kappa, row, col)


def test_the_standard_step_is_well_conditioned_with_the_three_cell_face():
    """The sand river at its starting state, banks of 0.07 yr, a step of 0.1 yr:
    with the mean of the two cells at the face the standard step's Jacobian is
    close to singular (condition number 2.3e17 when written); with the face
    taken from the cells above (kappa = -1: 8.5e2; kappa = 0: 1.5e3) it is not.
    Expected: above 1e12 for the mean, below 1e5 for the three-cell face."""
    def cond(**options):
        s = _sand(_energy_form="step", **options)
        return np.linalg.cond(_system(s, 0.1 * YR)[1])
    assert cond(_face_rule="centers", _face_upwind=0.5) > 1e12
    assert cond(_face_rule="law", _face_kappa=-1.0) < 1e5
    assert cond(_face_rule="law", _face_kappa=0.0) < 1e5


def test_the_run_that_broke_the_standard_step_is_taken_in_whole_steps():
    """Sand, supply doubled, Xi = 1, banks of 1e-6 yr, 14 steps of 0.1 yr: with
    the mean of the two cells at the face this run did not return (2026-11-28,
    2026-12-02). Expected with the three-cell face: every step in one part, no
    solve left unconverged."""
    s = _sand(Xi=1.0, banks=1e-6, _energy_form="step", _face_rule="law")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        parts = []
        for _ in range(14):
            s.evolve(1, 0.1 * YR)
            parts.append(s.last_substeps)
    assert parts == [1] * 14
    assert not [w for w in caught if "converge" in str(w.message)]


def test_beside_a_cell_without_a_channel_the_cells_own_load_crosses_the_face():
    """The capacity jumps at a cell without a channel, and a slope taken through
    it means nothing. Expected, with cell 5 held as channel-less: the faces
    below cells 4, 5 and 6 carry those cells' own loads, and the face below
    cell 7 a three-cell value that is not the cell's own."""
    s = _sand(_energy_form="step", _face_rule="law", _face_kappa=-1.0)
    _uneven(s)
    s._closed_fixed = np.zeros(s._n, bool)
    s._closed_fixed[5] = True
    H = s.z_f - s.z_t
    q = s._section(s.h, H, s.b)
    sf, _ = s._faces(s.h, H, s.b, q, s._face_slope(s.z_t, q))
    c = q["Qc"]
    np.testing.assert_allclose(sf["Qc"][4:7], c[4:7], rtol=1e-12, atol=0)
    assert abs(sf["Qc"][7] - c[7]) > 1e-9 * c[7]


def test_the_law_face_carries_a_width_no_more_than_twice_the_cells_own():
    """The face with the shape of the transport law (``_face_rule = "law"``)
    carries the channel's width from three cells. As a plain ratio of widths
    (``_face_ratio = "power"``) that is without bound where the channel above
    has filled to a width of millimeters, which stalled the gravel fill case
    under Wilcock and Crowe (docs/analysis-energy-forms/wc_diagnosis/REPORT.md);
    with each ratio as twice the one over the sum (``"bounded_width"``, the
    setting) it is at most twice the cell's own. Read on the width itself: the
    law is replaced by a unit load of 1, so that the channel's load at a face
    is the intermittency times the width carried there."""
    carried = {}
    for ratio in ("power", "bounded_width"):
        s = _sand(_energy_form="step", _face_rule="law", _face_kappa=0.0,
                  _face_ratio=ratio)
        # The closure is shared through rivers.RIVERS with other test files
        # run in the same process: replace its law only for this read.
        s.closure._unit_sediment_discharge = lambda R, S: np.ones_like(R * S)
        try:
            s._closed = np.zeros(s._n, bool)
            s._closed_fixed = s._closed.copy()
            b = s.b.copy()
            b[5] = 1e-3
            H = s.z_f - s.z_t
            sec = s._section(s.h, H, b)
            faces = s._faces(s.h, H, b, sec, s._face_slope(s.z_t, sec))[0]
            carried[ratio] = faces["Qc"][6] / s.intermittency / b[6]
        finally:
            del s.closure._unit_sediment_discharge
    assert carried["power"] > 10.0
    assert 1.0 < carried["bounded_width"] <= 2.0
