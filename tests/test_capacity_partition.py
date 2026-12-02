"""
The second way of dividing bed material inside a cell (AW, 2026-11-29),
``sediment_partition="capacity"``: the faces pass the sum of the channel's and the
floodplain's loads, and the cell divides its own gain or loss between floodplain
and channel as its own section divides its transport capacity.
"""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs",
                                "analysis-stage2-benchmark"))
from rivers import RIVERS, YR, net, k_w_for_widening_time    # noqa: E402

from fluvtree.closures.gravel import GravelClosure           # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402


def _solver(Xi=0.01, partition="capacity"):
    r = RIVERS["gravel"]
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    return EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi,
                                 k_w=k_w_for_widening_time(r, 0.07),
                                 sediment_partition=partition)


def _overbank(s):
    """A state set by hand with water over every floodplain and bank heights that
    change along the reach."""
    n = s._n
    eta = 0.55 + 0.25 * np.sin(0.7 * np.arange(n))
    return np.concatenate([s.z_t, s.z_t + eta * s.h, s.h])


def test_the_name_is_checked():
    with pytest.raises(ValueError):
        _solver(partition="shares")


def test_the_floodplain_takes_its_share_of_the_gain_of_the_cell():
    """Read: the floodplain row of the residual at an overbank state, with no
    exchange (Xi = 0). Expected: the rise of the floodplain, plus the cell's net
    export (the two loads at the face below less the two at the faces above and
    the supply) times the floodplain's share of the cell's own transport, over the
    floodplain's area; each piece computed here from the sections. (Under the
    three-cell face some face of this state has a negative load, and the solver
    would refuse it; the identity is read with that refusal off.)"""
    s = _solver(Xi=0.0)
    s._refuse_negative_loads = False
    n, dt = s._n, 0.01 * YR
    x = _overbank(s)
    zt, zf, h = x[:n], x[n:2 * n], x[2 * n:]
    old = (s.z_t, s.z_f, s.b)
    s._closed_fixed = np.zeros(n, bool)
    res, b, _ = s._reduced(zt, zf, h, s.b.copy(), old, dt, False)
    sec = s._section(h, zf - zt, b)
    faces, _ = s._faces(h, zf - zt, b, sec, s._face_slope(zt, sec))
    out = faces["Qc"] + faces["Qf"]
    arriving = s._supply.copy()
    inner = s._inner
    np.add.at(arriving, s._fd[inner], out[s._fu[inner]])
    share = sec["Qf"] / (sec["Qc"] + sec["Qf"])
    assert np.all(share > 0) and np.all(share < 1)
    expected = (zf - s.z_f) + dt * share * (out - arriving) / (
        (1 - s.lambda_p) * (s._Bn - b) * s._Lcell)
    np.testing.assert_allclose(res[n:2 * n], expected, rtol=1e-10, atol=1e-13)


def test_jacobian_matches_differences_of_the_residual():
    """All three blocks of rows, each compared at its own size, in the columns of
    the first six cells, at the overbank state, with and without exchange. With
    face sections and the centered energy slope, for which this state was set:
    its loads change by orders of magnitude from cell to cell, the three-cell
    face (the default) gives a negative load there, and the solver refuses the
    state. The three-cell face's Jacobian is checked in test_three_cell_face.py."""
    for Xi in (0.0, 0.01):
        s = _solver(Xi=Xi)
        s._energy_form, s._face_rule = "centered", "section"
        n, dt = s._n, 0.01 * YR
        x = _overbank(s)
        old = (s.z_t, s.z_f, s.b)
        s._closed_fixed = np.zeros(n, bool)
        res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
        J = J.toarray()
        for block in range(3):
            for node in range(6):
                k = block * n + node
                e = 1e-5 * (1.0 if block < 2 else x[k])     # central differences
                y = x.copy(); y[k] += e
                z = x.copy(); z[k] -= e
                column = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
                          - s._reduced(z[:n], z[n:2 * n], z[2 * n:], b, old, dt, False)[0]
                          ) / (2 * e)
                for rows in (slice(0, n), slice(n, 2 * n), slice(2 * n, 3 * n)):
                    scale = np.max(np.abs(column[rows]))    # each block by its own size
                    if scale > 0:
                        assert np.max(np.abs(J[rows, k] - column[rows])) < 1e-4 * scale


def test_each_step_conserves_bed_material():
    """Five steps of a hundredth of a year after the supply doubles. Expected: the
    change of the stored bed material is the step's budget, supply less outflow,
    to within the solver's tolerance over the valley's area."""
    s = _solver()
    dt = 0.01 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(5):
            before = s.stored_volume()
            s.evolve(nt=1, dt=dt)
            supplied, leaving = s.boundary_fluxes()
            if s.last_substeps == 1:
                assert abs(s.stored_volume() - before - dt * (supplied - leaving)) \
                    <= 1e-6 * (1 - s.lambda_p) * np.sum(s._Bn * s._Lcell)
