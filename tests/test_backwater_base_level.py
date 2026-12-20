"""
Base level in time together with backwater: ``evolve(base_level=f)`` with
``hydraulics``, without and with rock under the alluvium
(docs/analysis-backwater-base-level/NOTES.md).

What each test reads is the quantity the mechanism sets:
- the boundary itself: the bed elevation at base level (``z_bl``) and the
  water-surface elevation there (``water_surface_bl``) as the network carries
  them after a call, against the history, and the depths the solver leaves
  against a fresh solve of the flow over the final bed with that boundary;
- a water surface in time: the same two boundary fields, and the depths;
- the processes: the same boundary fields after ``SandBed.step``, and its bed
  against the solver's own run;
- a constant history: every field written, against the run with no history
  (an identity, to the bit);
- the limit of normal depth everywhere (a wall-bound uniform reach with a
  normal outlet): the bed after a base-level fall, against the same run under
  normal flow.
"""

import warnings

import numpy as np
import pytest

from fluvtree.closures.sand import SandClosure
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.processes import SandBed, build_network
from fluvtree.solvers import FiniteVolumeSolver

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
N, DX, S0, Q, B = 40, 2e3, 1.5e-4, 300.0, 50.0   # wall-bound: self-formed 60.7 m
X = DX * np.arange(N)
X_BL = DX * N
QS0 = float(SAND.sediment_discharge_fixed_width(Q, S0, B))
ROCK = dict(floor_scale=0.5, rock_K=1e-9)
FIELDS = ("z", "h", "water_surface", "b")


def _run(level, base_level=None, rock=False, z_bl=0.0, nt=4, dt=50 * YR, **kw):
    """A uniform reach at grade over base level ``z_bl``, after ``nt`` steps;
    ``level``: the water surface at base level (None: normal flow)."""
    z = z_bl + S0 * (X_BL - X)
    rn = build_network([[]], [[]], [X], [z.copy()], [np.full(N, Q)],
                       [np.full(N, B)], x_bl=X_BL, z_bl=z_bl, Q_s_0=QS0)
    if rock:
        rn.set_segment_field(0, "z_floor", z - 0.3)
    s = FiniteVolumeSolver(
        rn, SAND, hydraulics=None if level is None else GraduallyVariedFlow(level),
        **(ROCK if rock else {}))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s.evolve(nt, dt, base_level=base_level, **kw)
    return rn, s


def _at_base_level(rn, name):
    return rn.get_node_field(rn.outlet_node(), name)


def _fall(t):
    return 0.7 - 0.1 * t / (200 * YR)


@pytest.mark.parametrize("rock", [False, True])
@pytest.mark.parametrize("level", [3.1, "normal"])
def test_a_constant_base_level_history_is_no_history(level, rock):
    """Base level held at 0.7 m and the water surface at 3.1 m: values at
    which ``0.7 + (3.1 - 0.7)`` is not 3.1 in floating point, so that the
    water surface must be moved by the bed's own change (zero) to stay put."""
    a, _ = _run(level, None, rock, z_bl=0.7)
    b, _ = _run(level, lambda t: 0.7, rock, z_bl=0.7)
    assert _at_base_level(b, "water_surface_bl") == level
    for name in FIELDS + (("z_floor",) if rock else ()):
        assert np.array_equal(a.get_segment_field(0, name),
                              b.get_segment_field(0, name)), name


@pytest.mark.parametrize("rock", [False, True])
def test_the_water_surface_at_base_level_moves_with_the_bed_there(rock):
    """A water surface given as an elevation keeps its depth over the bed at
    base level: after the call the network carries both at the history's value
    at the end of the last step, and the depths written are those of the flow
    over the final bed with that boundary."""
    rn, s = _run(3.1, _fall, rock, z_bl=0.7, step_control=False)
    t = 0.0
    for _ in range(4):                       # the clock as the solver adds it
        t += 50 * YR
    assert _at_base_level(rn, "z_bl") == _fall(t) == s.z_bl
    assert _fall(t) < 0.61                   # it has moved
    assert _at_base_level(rn, "water_surface_bl") == 3.1 + (_fall(t) - 0.7)
    z = np.asarray(rn.get_segment_field(0, "z"), float)
    h = s.hydraulics.solve(z, s._valley_width(z))[0]
    assert np.allclose(rn.get_segment_field(0, "h"), h, rtol=0, atol=1e-8)
    if rock:
        assert np.all(z >= rn.get_segment_field(0, "z_floor"))


def test_a_fall_at_normal_depth_everywhere_is_the_fall_under_normal_flow():
    """A wall-bound uniform reach with a normal outlet is at normal depth
    everywhere, and stays near it through a slow fall of base level (0.1 m in
    1000 yr over 80 km): the bed follows the run under normal flow. Measured:
    4.3e-4 m apart at most, of a fall of 0.1 m (NOTES.md); 0.1 m apart where
    the flow does not take the moved base level."""
    def fall(t):
        return -0.1 * t / (1000 * YR)

    bed = [np.asarray(_run(level, fall, nt=20, dt=50 * YR)[0].get_segment_field(
        0, "z"), float) for level in ("normal", None)]
    assert np.max(np.abs(bed[1] - S0 * (X_BL - X))) > 0.09     # the bed fell
    assert np.max(np.abs(bed[0] - bed[1])) < 1e-3


@pytest.mark.parametrize("rock", [False, True])
def test_base_level_set_between_calls_is_base_level_in_time_with_backwater(rock):
    """With a normal outlet, ``z_bl`` set on the network before every call of
    one step, at its value at the step's end, solves the same steps as
    ``evolve(base_level=f)``. Not to the bit, as it is under normal flow
    (tests/test_forcing_order.py): each call starts Newton from the flow solved
    again over its first bed, so the two agree to the tolerance of the solve.
    Measured at ``tol = 1e-10``: 1.4e-14 m apart (rock: 5.3e-15 m), where the
    fall moves the bed by 0.0995 m (0.0697 m); NOTES.md."""
    kw = dict(step_control=False, tol=1e-10)
    ref, _ = _run("normal", _fall, rock, z_bl=0.7, **kw)
    held, _ = _run("normal", None, rock, z_bl=0.7, **kw)
    rn, s = _run("normal", None, rock, z_bl=0.7, nt=0)
    t = 0.0
    for _ in range(4):
        t += 50 * YR
        rn.set_z_bl(_fall(t))
        s.evolve(1, 50 * YR, **kw)

    def z(net):
        return np.asarray(net.get_segment_field(0, "z"), float)

    assert np.max(np.abs(z(rn) - z(ref))) < 1e-10
    assert np.max(np.abs(z(ref) - z(held))) > 0.05      # and the fall is felt


def _rise(t):
    return 3.1 + 2.0 * t / (200 * YR)


@pytest.mark.parametrize("rock", [False, True])
@pytest.mark.parametrize("base_level", [None, _fall])
def test_a_water_surface_in_time_is_taken_as_it_is(base_level, rock):
    """``water_level`` as a function of time: the water surface at base level
    follows it whatever the bed there does (held, or falling on its own
    history), and the depths written are those of the flow over the final bed
    with that boundary."""
    rn, s = _run(3.1, base_level, rock, z_bl=0.7, step_control=False,
                 water_level=_rise)
    t = 0.0
    for _ in range(4):
        t += 50 * YR
    assert _at_base_level(rn, "water_surface_bl") == _rise(t) > 5.0
    assert _at_base_level(rn, "z_bl") == (0.7 if base_level is None else _fall(t))
    z = np.asarray(rn.get_segment_field(0, "z"), float)
    h = s.hydraulics.solve(z, s._valley_width(z))[0]
    assert np.allclose(rn.get_segment_field(0, "h"), h, rtol=0, atol=1e-8)


def test_a_water_surface_in_time_needs_backwater():
    with pytest.raises(ValueError, match="needs hydraulics"):
        _run(None, water_level=_rise)


KW = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0, backwater=True)


def _net(z_bl=0.7):
    return build_network([[]], [[]], [X], [z_bl + S0 * (X_BL - X)],
                         [np.full(N, Q)], [np.full(N, B)], x_bl=X_BL, z_bl=z_bl,
                         Q_s_0=QS0)


@pytest.mark.parametrize("rock", [False, True])
def test_the_process_takes_base_level_with_backwater(rock):
    """``SandBed(backwater=True, base_level=f)`` is the solver's run: the same
    bed, and the boundary fields moved together."""
    rn = _net()
    if rock:
        rn.set_segment_field(0, "z_floor", rn.get_segment_field(0, "z") - 0.3)
    SandBed(rn, water_level=3.1, base_level=_fall, **KW,
            **(dict(rock_K=1e-9, floor_scale=0.5) if rock else {})).step(50 * YR, nt=4)
    ref, _ = _run(3.1, _fall, rock, z_bl=0.7)
    assert np.array_equal(rn.get_segment_field(0, "z"), ref.get_segment_field(0, "z"))
    for name in ("z_bl", "water_surface_bl"):
        assert _at_base_level(rn, name) == _at_base_level(ref, name)
    assert _at_base_level(rn, "water_surface_bl") - _at_base_level(rn, "z_bl") \
        == pytest.approx(2.4, abs=1e-12)


def test_the_process_takes_a_water_surface_in_time():
    """A callable ``water_level``: at binding the network carries its value at
    the network's time, and after a step its value at the step's end; the bed
    is that of the solver given the same history."""
    rn = _net()
    proc = SandBed(rn, water_level=_rise, **KW)
    assert _at_base_level(rn, "water_surface_bl") == _rise(0.0)
    assert proc.water_level is _rise
    proc.step(50 * YR, nt=4)
    ref, _ = _run(3.1, None, z_bl=0.7, water_level=_rise)
    assert _at_base_level(rn, "water_surface_bl") \
        == _at_base_level(ref, "water_surface_bl") > 5.0
    assert np.array_equal(rn.get_segment_field(0, "z"), ref.get_segment_field(0, "z"))
    assert _at_base_level(rn, "z_bl") == 0.7
