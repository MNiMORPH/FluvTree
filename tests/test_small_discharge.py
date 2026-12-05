"""
The evolving channel at small discharge (docs/analysis-small-discharge/NOTES.md).

- A step after a change of discharge starts from the depth moved with the
  discharge as normal flow's is, h (Q / Q_of_h)^(3/5): the segment field
  ``Q_of_h`` is the discharge that the depth belongs to, written with it.
- The width's relaxation over a step takes exp(-arg) for the cells whose value
  it keeps alone; elsewhere (a cell at its balance to rounding, whose rate is
  rounding of the other sign) arg can be large and negative and exp overflows.

Network: gravel (D = 0.03 m, k_w = 4.880e-4, Xi = 0.1), two tributaries of
5 km (5 nodes, 1 km apart) joining a trunk of 5 km, slope 0.005, valley 500 m,
100 m3/s in each tributary.
"""

import warnings

import numpy as np

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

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


# A state met in the scaled form at 1e-12 of tributary 1's discharge on this
# network (captured from a step of the solver before this change). Cell 3 (in
# tributary 0) is at its balance to 1.7e-16 of its width from the second part
# of the relaxation on, where its rate is rounding of the other sign: arg is
# -7.9e3 in each of the 15 parts after the first.
_RELAX_H = np.array([
    5.5152179726743156e-01, 6.6687147018294202e-01, 6.1906854547575085e-01,
    7.3628039952285018e-01, 4.4186855754638871e-01, 4.5757580621451831e-08,
    3.3281938302419144e-08, 4.5488950519932595e-08, 3.3170167816505829e-08,
    4.5322691324899067e-08, 2.4855464934896870e-01, 3.8914762511433948e-01,
    3.8905630657940643e-01, 3.8900014467489347e-01, 3.8894951143367584e-01])
_RELAX_BANK = np.array([
    0.4778673678546088, 0.5797708826773414, 0.5064836132064856, 0.5268243685255912,
    0.3826227473775361, 0.5965689846660328, 0.5948333941635402, 0.5933086856144644,
    0.5920830041300567, 0.591164237509422, 0.050625786447584226, 0.5900701895115641,
    0.5898626461864466, 0.5897149174432817, 0.589587049197159])
_RELAX_WIDTH = np.array([
    99.37348399760775, 79.70443052950199, 76.27349865724972, 23.92957290410174,
    107.79144458023258, 102.19499588543442, 102.49036452847459, 102.73901672327602,
    102.93350990362191, 103.07688515189662, 206.38498930947225, 206.4557694153136,
    206.51115943386088, 206.54653520331212, 206.57709415693202])
_RELAX_DT = 78750000.0


def test_the_width_relaxation_does_not_overflow_near_a_balance():
    """``_width_relaxation`` at a state where, in a part of the relaxation
    after the first, a cell stands at its balance to rounding and its rate is
    rounding of the other sign: under errstate(all="raise", under="ignore")
    it raises nothing (before: overflow in exp, for a value that was then
    thrown away), and every width is what the expression gives with the
    overflow ignored (the same numbers in every kept cell)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(_network(), GravelClosure(D=0.03), Xi=0.1, k_w=4.880e-4,
                                  hydraulics_form="scaled")
        _set_trib(s.network, 1e-12)
        s._take_state()
    args = (_RELAX_H, _RELAX_BANK, _RELAX_WIDTH, _RELAX_DT)
    with np.errstate(over="ignore"):
        quiet = s._width_relaxation(*args)
    with np.errstate(all="raise", under="ignore"):
        b = s._width_relaxation(*args)
    assert np.array_equal(b, quiet)
    assert np.all(np.isfinite(b))


def _stepped():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(_network(), GravelClosure(D=0.03), Xi=0.1, k_w=4.880e-4)
        s.evolve(1, 3.15576e7)
    return s


def test_the_depth_carries_its_discharge_on_the_network():
    """After a step the segment field ``Q_of_h`` is the discharge of the step."""
    s = _stepped()
    for seg, q in ((0, QT), (1, QT), (2, 2 * QT)):
        assert np.array_equal(s.network.get_segment_field(seg, "Q_of_h"), np.full(N, q))


def test_a_changed_discharge_starts_from_the_depth_moved_with_it():
    """Tributary 1 cut to 1e-9 of its discharge: the state taken before the
    step has the depth of every node times (Q / Q_of_h)^(3/5), and ``Q_of_h``
    is then the new discharge. Tributary 0, whose discharge is the same, keeps
    its depth to the bit."""
    s = _stepped()
    h, q = s.h.copy(), s._Qn.copy()
    _set_trib(s.network, 1e-9)
    s._take_state()
    assert np.array_equal(s._Q_h, s._Qn) and not np.array_equal(s._Qn, q)
    assert np.allclose(s.h, h * (s._Qn / q) ** 0.6, rtol=1e-14, atol=0)
    trib0 = slice(s._starts[0], s._starts[0] + s._lengths[0])
    trib1 = slice(s._starts[1], s._starts[1] + s._lengths[1])
    assert np.array_equal(s.h[trib0], h[trib0])
    assert np.all(s.h[trib1] < 1e-5 * h[trib1])


def test_a_network_without_the_depths_discharge_keeps_its_depth():
    """Without ``Q_of_h`` the depth is taken as the present discharge's."""
    s = _stepped()
    h = s.h.copy()
    for seg in range(3):
        s.network.remove_segment_field(seg, "Q_of_h")
    _set_trib(s.network, 1e-9)
    s._take_state()
    assert np.array_equal(s.h, h)
    assert np.array_equal(s._Q_h, s._Qn)
