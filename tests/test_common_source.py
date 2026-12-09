"""
One source and sink of bed material, common to the solvers: the segment fields
``source`` (the whole valley floor), ``channel_source``, ``floodplain_source``
and ``source_channel_fraction``, set by the network's own methods and read by
the solvers before every step; the evolving channel takes them, and a process's
``uplift`` and ``source_sink``, inside its step (docs/analysis-common-source/).

What each test reads is what the change acts on: the fields that the setters
write; the rise of the thalweg and of the floodplain where no water flows, so
that the sources alone move them; the stored bed material against what crossed
the boundaries and what the sources brought; what the sources add to the
Jacobian against what they add to the residuals; and, in the two solvers with
one store, the bed and the BDF2 history.
"""

import warnings

import numpy as np
import pytest

import fluvtree as ft
from fluvtree.common.rates import elevation_rate
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.base import UnusedSourceWarning
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net

U = 1e-3 / YR                                    # 1 mm/yr


def _y():
    """Two tributaries and a trunk, five nodes each."""
    xs = [np.linspace(0.0, 4000.0, 5), np.linspace(0.0, 4000.0, 5),
          np.linspace(5000.0, 9000.0, 5)]
    return build_network([[], [], [0, 1]], [[2], [2], []], x=xs,
                         z=[0.001 * (10000.0 - x) for x in xs],
                         Q=[np.full(5, 25.0), np.full(5, 25.0), np.full(5, 50.0)],
                         B=[np.full(5, 200.0)] * 3, S0=0.001, x_bl=10000.0, z_bl=0.0)


# --- the network's setters ---------------------------------------------------

def test_the_setters_write_the_fields_in_every_form():
    net = _y()
    net.set_source(U)
    assert all(np.array_equal(net.get_segment_field(s, "source"), np.full(5, U))
               for s in net.segment_ids)
    net.set_source([1.0, 2.0, np.arange(5.0)])           # one per segment
    assert np.array_equal(net.get_segment_field(1, "source"), np.full(5, 2.0))
    assert np.array_equal(net.get_segment_field(2, "source"), np.arange(5.0))
    net.set_source(lambda x: 1e-3 * x, seg=2)            # a function of x, one segment
    assert np.array_equal(net.get_segment_field(2, "source"),
                          1e-3 * np.linspace(5000.0, 9000.0, 5))
    assert np.array_equal(net.get_segment_field(0, "source"), np.full(5, 1.0))
    net.set_source(U, channel_fraction=0.25)
    assert np.array_equal(net.get_segment_field(0, "source_channel_fraction"),
                          np.full(5, 0.25))
    net.set_source(U, seg=0)                             # by width again on segment 0
    with pytest.raises(KeyError):
        net.get_segment_field(0, "source_channel_fraction")
    assert np.array_equal(net.get_segment_field(1, "source_channel_fraction"),
                          np.full(5, 0.25))
    net.set_channel_source(-U, seg=1)
    net.set_floodplain_source(2.0 * U)
    assert np.array_equal(net.get_segment_field(1, "channel_source"), np.full(5, -U))
    with pytest.raises(KeyError):
        net.get_segment_field(0, "channel_source")
    assert np.array_equal(net.get_segment_field(2, "floodplain_source"), np.full(5, 2.0 * U))
    # grains delivered at a volume rate, spread over an area, with porosity
    assert elevation_rate(0.6, 1000.0, 0.4) == 0.6 / (0.6 * 1000.0)


# --- the evolving channel where no water flows: the sources alone ------------

def _dry(setter, T=100 * YR):
    """The rise of thalweg and floodplain, and the change of width, over a
    step ``T`` with no discharge and no supply, under the sources that
    ``setter(net)`` puts on the network."""
    net = _net()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST)
        net.set_segment_field(0, "Q", np.zeros(len(s.x[0])))
        net.set_Q_s_0(0.0)
        setter(net)
        zt, zf, b = s.z_t.copy(), s.z_f.copy(), s.b.copy()
        s.evolve(1, T)
    return s.z_t - zt, s.z_f - zf, s.b - b, b, s._Bn


def test_a_source_over_the_valley_raises_thalweg_and_floodplain_alike():
    dzt, dzf, db, _, _ = _dry(lambda net: net.set_source(U))
    UT = U * 100 * YR
    assert np.allclose(dzt, UT, rtol=1e-11, atol=0) and np.allclose(dzf, UT, rtol=1e-11, atol=0)
    assert np.all(db == 0)
    dzt, dzf, _, _, _ = _dry(lambda net: net.set_source(-U))        # a sink
    assert np.allclose(dzt, -UT, rtol=1e-11, atol=0) and np.allclose(dzf, -UT, rtol=1e-11, atol=0)


def test_a_source_given_to_the_channel_raises_the_thalweg_alone():
    # 10 yr: the channel fills by 0.05 m and its banks stay above the relief
    # floor (in 100 yr it would fill to the floor, and the floodplain take the rest)
    T = 10 * YR
    dzt, dzf, db, b, B = _dry(lambda net: net.set_source(U, channel_fraction=1.0), T)
    assert np.allclose(dzt, U * T * B / b, rtol=1e-11, atol=0)
    assert np.all(dzf == 0) and np.all(db == 0)
    dzt, dzf, _, b, B = _dry(lambda net: net.set_source(U, channel_fraction=0.3), T)
    assert np.allclose(dzt, U * T * 0.3 * B / b, rtol=1e-11, atol=0)
    assert np.allclose(dzf, U * T * 0.7 * B / (B - b), rtol=1e-11, atol=0)


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_channel_and_floodplain_sources_each_raise_their_own_surface(sign):
    UT = sign * U * 100 * YR
    dzt, dzf, db, _, _ = _dry(lambda net: net.set_channel_source(sign * U))
    assert np.allclose(dzt, UT, rtol=1e-11, atol=0) and np.all(dzf == 0) and np.all(db == 0)
    dzt, dzf, db, _, _ = _dry(lambda net: net.set_floodplain_source(sign * U))
    assert np.allclose(dzf, UT, rtol=1e-11, atol=0) and np.all(dzt == 0) and np.all(db == 0)


# --- with flow: the budget, uplift, a steady state ---------------------------

@pytest.mark.parametrize("case", ["source", "sink", "fraction", "channel and floodplain",
                                  "uplift"])
def test_the_stored_bed_material_changes_by_what_the_sources_bring(case):
    """Backward Euler: over each part of a step the store changes by its length
    times (supplied - leaving + brought by the sources) at the end of the part
    (the budget of test_each_step_conserves_bed_material, with its bound)."""
    net = _net()
    setters = {"source": lambda: net.set_source(U), "sink": lambda: net.set_source(-U),
               "fraction": lambda: net.set_source(U, channel_fraction=0.8),
               "channel and floodplain": lambda: (net.set_channel_source(U),
                                                  net.set_floodplain_source(-U)),
               "uplift": lambda: None}
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=1e-4)
    setters[case]()
    budget = [0.0]
    finish = s._finish_step

    def finished():
        finish()
        supplied, leaving = s.boundary_fluxes()
        budget[0] += s.last_substep_lengths[-1] * (supplied - leaving + s.source_volume_rate())
    s._finish_step = finished
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(3):
            before, budget[0] = s.stored_volume(), 0.0
            s.evolve(1, 250 * YR, source_rate=U if case == "uplift" else None)
            change = s.stored_volume() - before
            brought = 250 * YR * s.source_volume_rate()
            assert abs(brought) > 0.5 * abs(change)             # the sources count
            assert abs(change - budget[0]) <= s.last_substeps * 1e-6 * (
                1 - s.lambda_p) * np.sum(s._Bn * s._Lcell)
            assert change == pytest.approx(budget[0], rel=1e-6)


def test_uplift_through_the_process_is_the_source_field_to_the_bit():
    beds = []
    for through in ("process", "field", "none"):
        net = _net(x=np.linspace(0.0, 100e3, 26))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if through == "process":
                p = ft.EvolvingChannel(net, closure=GRAVEL, Xi=0.1, k_w=1e-4, uplift=U)
            else:
                p = ft.EvolvingChannel(net, closure=GRAVEL, Xi=0.1, k_w=1e-4)
                if through == "field":
                    net.set_source(U)
            p.step(200 * YR, nt=3)
        s = p.solver
        beds.append(np.concatenate([s.z_t, s.z_f, s.b, s.h]))
    assert np.array_equal(beds[0], beds[1])
    assert np.min(beds[0][:26] - beds[2][:26]) > 0.05         # it raised the thalweg
    with pytest.raises(KeyError):                       # the process's is not written
        net.get_segment_field(0, "uplift")


def test_a_steady_state_under_uplift_carries_the_supply_and_the_uplifted_material():
    """At a steady state the store does not change: the outflow is the supply
    plus U (1 - lambda_p) times the valley's area. The channel steepens to
    carry it."""
    net = _net(x=np.linspace(0.0, 100e3, 26))
    p = ft.EvolvingChannel(net, closure=GRAVEL, Xi=1.0, k_w=1e-2, uplift=U)
    s = p.solver
    area = float(np.sum(s._Bn * s._Lcell))
    slope0 = (s.z_f[0] - s.z_f[-1]) / 1e5
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for dt in (1e2, 1e3, 1e4, 1e5):
            p.step(dt * YR, nt=10)
    supplied, leaving = s.boundary_fluxes()
    brought = U * (1.0 - s.lambda_p) * area
    assert s.source_volume_rate() == pytest.approx(brought, rel=1e-14)
    assert abs(leaving - supplied - brought) < 1e-8 * leaving       # measured 2e-10
    assert (s.z_f[0] - s.z_f[-1]) / 1e5 > 1.04 * slope0               # steeper


# --- the Jacobian ------------------------------------------------------------

def _source_jacobian_miss(s, sources):
    """What the sources add to the Jacobian of ``_system``, against central
    differences of what they add to its residuals, relative to the largest of
    those differences."""
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR
    none = {key: np.zeros(n) for key in sources}

    def system(x, q, jacobian):
        s._sources = q
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, jacobian)

    x = np.concatenate([zt, zf, h])
    dJ = system(x, sources, True)[2].toarray() - system(x, none, True)[2].toarray()
    miss = size = 0.0
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        dR = ((system(xp, sources, False)[0] - system(xp, none, False)[0])
              - (system(xm, sources, False)[0] - system(xm, none, False)[0])) / (2.0 * dx)
        miss, size = max(miss, np.abs(dR - dJ[:, k]).max()), max(size, np.abs(dR).max())
    return miss / size


@pytest.mark.parametrize("case", ["by width", "fraction", "channel and floodplain"])
def test_the_jacobian_holds_the_sources(case):
    """Measured 2.8e-6, 2.6e-6, 1.5e-6: the solver's own forward differences
    of the width (a step of 1e-7 of the depth), the same at central-difference
    steps of 1e-6 and 1e-7 (docs/analysis-common-source/NOTES.md)."""
    net = _net(2.0, x=np.linspace(0.0, 100e3, 21))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST)
        s.evolve(1, 20 * YR)
    big = 10.0 * U
    {"by width": lambda: net.set_source(big),
     "fraction": lambda: net.set_source(big, channel_fraction=0.8),
     "channel and floodplain": lambda: (net.set_channel_source(big),
                                        net.set_floodplain_source(-0.5 * big))}[case]()
    assert _source_jacobian_miss(s, s._read_sources(source_rate=0.5 * big)) < 1e-5


# --- the two solvers with one store ------------------------------------------

def _reach():
    x = np.linspace(0.0, 9000.0, 10)
    return build_network([[]], [[]], x=[x], z=[0.001 * (10000.0 - x)], Q=[np.full(10, 50.0)],
                         B=[np.full(10, 200.0)], S0=0.001, x_bl=10000.0, z_bl=0.0)


SOLVERS = {"finite-volume": lambda net: FiniteVolumeSolver(net, GRAVEL),
           "diffusion": lambda net: DiffusionSolver(net, GRAVEL)}


@pytest.mark.parametrize("solver", list(SOLVERS))
def test_sources_for_one_store_are_named_once_and_not_used(solver):
    beds = []
    for with_fields in (False, True):
        net = _reach()
        net.set_source(U)
        s = SOLVERS[solver](net)
        if with_fields:
            net.set_channel_source(5 * U)
            net.set_floodplain_source(-5 * U, seg=0)
            with pytest.warns(UnusedSourceWarning) as told:
                s.evolve(3, 200 * YR)
                s.evolve(3, 200 * YR)
            assert sorted(str(w.message).split("'")[1] for w in told
                          if w.category is UnusedSourceWarning) == [
                "channel_source", "floodplain_source"]
        else:
            s.evolve(3, 200 * YR)
            s.evolve(3, 200 * YR)
        beds.append(np.asarray(net.get_segment_field(0, "z")).copy())
    assert np.array_equal(beds[0], beds[1])


@pytest.mark.parametrize("solver", list(SOLVERS))
def test_a_source_changed_between_steps_keeps_the_history(solver):
    """A change of the source is a change of forcing, the source at the end of
    the next step: BDF2 goes on through it, and that step is not the
    self-starting first step of a solver set up on that state with that
    source (tests/test_forcing_order.py: the order this keeps)."""
    net = _reach()
    net.set_source(U)
    s = SOLVERS[solver](net)
    s.evolve(3, 200 * YR)
    twin = _reach()
    twin.set_segment_field(0, "z", np.asarray(net.get_segment_field(0, "z")).copy())
    for n in (net, twin):
        n.set_source(-2.0 * U)
    t = SOLVERS[solver](twin)
    s.evolve(1, 200 * YR)
    t.evolve(1, 200 * YR)
    assert np.max(np.abs(np.asarray(net.get_segment_field(0, "z"))
                         - twin.get_segment_field(0, "z"))) > 1e-6
