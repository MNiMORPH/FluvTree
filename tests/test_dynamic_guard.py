"""
The guard between the base models and the dynamic models
(docs/PLAN-dynamic-width-build.md, Sect. 1).

The closure's equilibrium relation (``channel_width``, ``channel_depth``,
``friction_slope_self_formed``) belongs to the base GRLP and SRLP style models. A
dynamic model carries its channel width as a state: it may use the relation to set
its initial condition, and must not call it during a run.

What the test reads is the call itself: after the solver is built, the three
methods of its closure are replaced by functions that raise, and the solver is
stepped.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
Q, B, S0 = 100.0, 500.0, 0.005
X = np.linspace(0.0, 100e3, 101)
X_BL = X[-1] + (X[1] - X[0])

EQUILIBRIUM_RELATION = ("channel_width", "channel_depth", "friction_slope_self_formed")


class EquilibriumRelationCalled(AssertionError):
    pass


def _forbid_equilibrium_relation(closure, monkeypatch):
    for name in EQUILIBRIUM_RELATION:
        def raiser(*args, _name=name, **kwargs):
            raise EquilibriumRelationCalled(
                f"a dynamic solver called the closure's {_name} during a run")
        monkeypatch.setattr(closure, name, raiser)


def _gravel_river(closure, supply_factor):
    return build_network(
        [[]], [[]], x=[X.copy()], z=[S0 * (X_BL - X)], Q=[np.full(X.size, Q)],
        B=[np.full(X.size, B)], x_bl=X_BL, z_bl=0.0, water_surface_bl="normal",
        Q_s_0=supply_factor * float(closure.sediment_discharge(Q, S0)))


def test_the_guard_catches_a_call(monkeypatch):
    """The instrument bites: a patched closure raises on each of the three methods."""
    closure = GravelClosure(D=0.03)
    _forbid_equilibrium_relation(closure, monkeypatch)
    with pytest.raises(EquilibriumRelationCalled):
        closure.channel_width(Q, S0)
    with pytest.raises(EquilibriumRelationCalled):
        closure.channel_depth(S0)
    with pytest.raises(EquilibriumRelationCalled):
        closure.friction_slope_self_formed(1.0)


def test_evolving_channel_solver_does_not_call_the_equilibrium_relation_in_a_step(monkeypatch):
    """Unit-like form of the next test (in the long tier): one step of a year,
    which the solver takes in two parts (one solve fails and the part is
    halved: with the default relief and its floor; in one part on a flat
    floodplain), so that the halving of a part is passed here as well."""
    closure = GravelClosure(D=0.03)
    solver = EvolvingChannelSolver(_gravel_river(closure, 0.5), closure, Xi=1.0, k_w=1e-2)
    _forbid_equilibrium_relation(closure, monkeypatch)       # after initialization
    solver.evolve(nt=1, dt=YR)
    assert solver.last_substeps == 2


@pytest.mark.long
def test_evolving_channel_solver_does_not_call_the_equilibrium_relation(monkeypatch):
    closure = GravelClosure(D=0.03)
    solver = EvolvingChannelSolver(_gravel_river(closure, 0.5), closure, Xi=1.0, k_w=1e-2)
    _forbid_equilibrium_relation(closure, monkeypatch)       # after initialization
    solver.evolve(nt=2, dt=10 * YR)
