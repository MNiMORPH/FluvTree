"""
What arrives at a cell, and where: the channel or the floodplain
(``EvolvingChannelSolver._arriving``).

Water that returns to a channel from one section to the next brings its share of
the floodplain's load. Water that leaves a channel does so from above its banks and
carries the mean concentration of that layer (the Rouse profile), and never more
than the load that stands there. The supply at a head is divided as the head
section divides its own transport.
"""

import copy

import numpy as np
import pytest

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

from test_dynamic_against_base import RIVERS, net, k_w_for_widening_time


def _overbank_state(solver, bank_height_over_depth):
    """The solver's sections with each cell's bank at the given fraction of its
    flow depth (a state set by hand; it need not satisfy the equations)."""
    h = solver.h.copy()
    return h, solver._section(h, np.asarray(bank_height_over_depth) * h, solver.b.copy())


def _sand_solver():
    r = RIVERS["sand"]
    return EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0,
                                 k_w=k_w_for_widening_time(r, 1e-6),
                              sediment_partition="rouse")


def test_water_leaving_a_channel_carries_the_concentration_above_its_banks():
    """Read: the load arriving on a floodplain. Expected, from the closure and the
    sections alone: the floodplain load of the cell above, plus the water that
    left its channel times the mean concentration above its banks."""
    s = _sand_solver()
    eta = np.linspace(0.95, 0.60, s._n)            # more overbank downstream
    h, sec = _overbank_state(s, eta)
    a = s._arriving(sec)
    inner = s._inner
    fu, fd = s._fu[inner], s._fd[inner]
    assert np.all(sec["phi"][fd] > sec["phi"][fu]) and not a["capped"].any()
    c = s.closure
    R_c = sec["Qc"] * 0 + h                        # wide channel: depth
    part, ratio = c.load_above(eta, R_c, sec["S"])
    left = (sec["phi"][fd] - sec["phi"][fu]) / (1 - sec["phi"][fu])   # of its water
    expected = sec["Qf"][fu] + ratio[fu] * left * sec["Qc"][fu]
    got = a["Qf_in"][fd]
    np.testing.assert_allclose(got, expected, rtol=1e-12)
    # and it is a small part of what a well-mixed load would have sent
    mixed = sec["Qf"][fu] + left * sec["Qc"][fu]
    assert np.all(got - sec["Qf"][fu] < 0.05 * (mixed - sec["Qf"][fu]))


def test_no_more_leaves_than_stands_above_the_banks():
    s = _sand_solver()
    eta = np.where(np.arange(s._n) % 2 == 0, 0.999, 0.30)   # a sudden low bank
    h, sec = _overbank_state(s, eta)
    a = s._arriving(sec)
    assert a["capped"].any()
    inner = s._inner
    fu = s._fu[inner]
    part = s.closure.load_above(eta, h, sec["S"])[0]
    np.testing.assert_allclose(a["out"][a["capped"]], part[fu][a["capped"]], rtol=1e-12)


def test_water_returning_to_a_channel_brings_its_load():
    s = _sand_solver()
    eta = np.linspace(0.60, 0.95, s._n)            # less overbank downstream
    h, sec = _overbank_state(s, eta)
    a = s._arriving(sec)
    inner = s._inner
    fu, fd = s._fu[inner], s._fd[inner]
    assert np.all(sec["phi"][fd] < sec["phi"][fu])
    np.testing.assert_allclose(a["Qf_in"][fd],
                               sec["phi"][fd] / sec["phi"][fu] * sec["Qf"][fu], rtol=1e-12)


def test_the_supply_at_a_head_divides_as_the_head_section_divides_its_transport():
    s = _sand_solver()
    h, sec = _overbank_state(s, np.full(s._n, 0.7))
    a = s._arriving(sec)
    head = np.flatnonzero(s._supply > 0)
    assert head.size == 1
    share = sec["Qf"][head] / (sec["Qc"][head] + sec["Qf"][head])
    assert 0 < share[0] < 1
    np.testing.assert_allclose(a["Qf_in"][head], share * s._supply[head], rtol=1e-12)
    np.testing.assert_allclose(a["Q_in"][head], s._supply[head], rtol=1e-12)


@pytest.mark.parametrize("pattern", ["leaving", "returning", "capped"])
def test_jacobian_of_the_arrival_rule_matches_differences_of_the_residual(pattern):
    """The floodplain rows, where the rule acts, in the columns of the first six
    cells, at states set by hand in which water leaves the channels, returns to
    them, or leaves more than the layer above the banks holds, between the faces
    of a cell. So that the load above the banks is large enough to be seen, the
    closure is given a von Karman constant ten times too large (a Rouse number of
    0.2). (Bank heights that alternate from cell to cell would not do for the
    third: every face then has the same section, and no water moves sideways.)"""
    r = RIVERS["sand"]
    c = copy.copy(r["c"])
    c.kappa = 4.1
    s = EvolvingChannelSolver(net(r, 2.0), c, Xi=1.0, k_w=k_w_for_widening_time(r, 0.01),
                              sediment_partition="rouse")
    s._width_relaxed = False       # the states below were set for the width by its root
    n, dt = s._n, 0.1 * 3.15e7
    eta = {"leaving": np.linspace(0.95, 0.60, n), "returning": np.linspace(0.60, 0.95, n),
           "capped": 0.75 + 0.2 * np.sin(0.9 * np.arange(n))}[pattern]
    old = (s.z_t, s.z_f, s.b)
    x = np.concatenate([s.z_t, s.z_t + eta * s.h, s.h])
    res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
    sec = s._section(x[2 * n:], x[n:2 * n] - x[:n], b)
    a = s._arriving(s._faces(x[2 * n:], x[n:2 * n] - x[:n], b, sec,
                              s._face_slope(x[:n], sec))[0], sec["share"])
    assert {"leaving": (~a["back"] & ~a["capped"])[:-1].all(), "returning": a["back"].all(),
            "capped": a["capped"][:5].any()}[pattern]
    J = J.toarray()[n:2 * n]
    for block in range(3):
        for node in range(6):
            k = block * n + node
            e = 1e-7 * (1.0 if block < 2 else x[k])
            y = x.copy(); y[k] += e
            column = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
                      - res)[n:2 * n] / e
            assert np.max(np.abs(J[:, k] - column)) < 1e-4 * np.max(np.abs(column))
