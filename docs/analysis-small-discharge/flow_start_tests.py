"""
The evolving channel after a sharp change of discharge and at small discharge
(docs/analysis-small-discharge/NOTES.md).

- Where the depth on the network is not the flow over the bed as it stands at
  the discharge as it stands (after a change of discharge), the step's solve
  starts from the flow alone, solved from the normal depth
  (``_start_flow``); where it is, nothing is done. From the depth of the old
  discharge, a node whose discharge has fallen a billionfold starts as a pond
  with no friction, and Newton's iteration crawls at any length of part; a
  node whose discharge has come back a millionfold starts as a film far above
  critical flow, where no part of any length can start.
- The width's relaxation over a step takes exp(-arg) for the cells whose value
  it keeps alone; elsewhere arg can be large and negative and exp overflows.

Network: gravel (D = 0.03 m, k_w = 4.880e-4, Xi = 0.1), two tributaries of
5 km (5 nodes, 1 km apart) joining a trunk of 5 km, slope 0.005, valley 500 m,
100 m3/s in each tributary, steps of 20 yr.
"""

import warnings

import numpy as np
import pytest

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

YR = 3.15e7
DT = 20 * YR
N = 5
S = 0.005
QT = 100.0
XT = np.arange(N) * 1e3
XM = XT[-1] + 1e3 + np.arange(N) * 1e3
X_BL = XM[-1] + 1e3


def _network():
    zm = S * (X_BL - XM)
    zt = zm[0] + S * (XM[0] - XT)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()],
                         Q=[np.full(N, QT), np.full(N, QT), np.full(N, 2 * QT)],
                         B=[np.full(N, 500.0)] * 3, S0=S, x_bl=X_BL, z_bl=0.0,
                         water_surface_bl="normal")


def _set_trib(net, f):
    """Tributary 1 at f times its discharge, the trunk carrying the sum."""
    net.set_segment_field(1, "Q", np.full(N, f * QT))
    net.set_segment_field(2, "Q", np.full(N, (1.0 + f) * QT))


def _solver(form="plain"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(_network(), GravelClosure(D=0.03), Xi=0.1, k_w=4.880e-4,
                                  hydraulics_form=form)
        s.evolve(2, DT)
    return s


def _shortest_part(s):
    """The solve of the shortest part ``_march`` takes (2^-24 of the step),
    from the state as taken: whether it converges, and its residual [m]."""
    s._closed_fixed = s._closed.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = s._newton(DT * 2.0 ** -24, 1e-6, 50)
    return out[4], out[5]


@pytest.mark.parametrize("f", [1e-9, 0.5, 0.0])
def test_the_start_is_the_flow_where_the_depth_is_not_and_nothing_where_it_is(f):
    """After a step that converged, the start leaves the depth as it is, to
    the bit. After tributary 1's discharge is cut to f, the depth is the flow
    alone over the bed as it stands at the new discharge: every energy
    equation holds to the flow's tolerance (1e-9 m), where before the start
    the largest is off by meters."""
    s = _solver()
    s._take_state()
    h = s.h.copy()
    s._start_flow(1e-6)
    assert np.array_equal(s.h, h)
    _set_trib(s.network, f)
    s._take_state()
    before = np.max(np.abs(s._energy_rows(s.z_t, s.z_f, s.h, s.b)[0]))
    s._start_flow(1e-6)
    after = np.max(np.abs(s._energy_rows(s.z_t, s.z_f, s.h, s.b)[0]))
    assert before > 1.0 and after < 1e-9, (before, after)


@pytest.mark.parametrize("form", ["plain", "scaled"])
def test_after_a_billionfold_fall_the_shortest_part_converges(form):
    """Tributary 1 at 1e-9 of its discharge: the solve of the shortest part
    converges. From the depth of the old discharge (a pond at about 2.5e5
    times the new normal depth) it crawls: measured, 2.2e-3 m of residual
    after 50 iterations, against a tolerance of 1e-6 m, and ``_march``
    accepts it under-converged."""
    s = _solver(form)
    _set_trib(s.network, 1e-9)
    s._take_state()
    s._start_flow(1e-6)
    ok, norm = _shortest_part(s)
    assert ok, norm


def test_after_a_millionfold_return_the_shortest_part_converges():
    """Tributary 1 back from 1e-6 of its discharge to all of it: the solve of
    the shortest part converges. From the depth of the small discharge (a film
    of about 1e-4 m, Froude of order 1e5) the residual is 3.8e16 m after 50
    iterations, and no part of any length can start (the step raises). The
    state at the small discharge is its flow on the bed as it stands."""
    s = _solver()
    _set_trib(s.network, 1e-6)
    s._take_state()
    h, ok = s._flow_only(tol=1e-9, max_iter=400)
    assert ok
    s.h = h
    _set_trib(s.network, 1.0)
    s._take_state()
    s._start_flow(1e-6)
    ok, norm = _shortest_part(s)
    assert ok, norm
