"""
Physics-named long-profile processes on the in-tree alluvial_core engine.

``AlluvialProcess`` drives ``fluvtree.alluvial_core`` (GRLP's implicit engine,
closure-parameterized) from the canonical :class:`RiverNetwork` graph: it reads
``x, z, Q, B`` and the boundaries off the graph, evolves the long profile, and
writes ``z`` back. The transport **closure** selects the physics; ``GravelProcess``
and ``SandProcess`` are thin presets.

"Gravel"/"sand" are conventional shorthand -- the real discriminators are bank
stability (noncohesive grain-threshold vs cohesive mud banks) and form drag; see
the naming note in ``alluvial_core.closures``.

This is the in-tree successor to :class:`GRLPProcess`, which wraps the external
published ``grlp`` for cross-validation. Here the engine lives inside FluvTree and
a closure picks the model, so gravel and sand are the *same* process.

The process handles the engine's ordering gotchas internally: the closure is
attached before the upstream boundary is applied (so a flux boundary uses the
closure's exponent), matching the manual flow. Note sand still needs a sloped
initial ``z`` (its conductance is singular at ``S = 0``; see the parked issue).
"""

import numpy as np

from ..alluvial_core import Network as _EngineNetwork
from ..alluvial_core import GravelClosure, SandClosure


def _default_configure(engine_net):
    """BDF2 + iterate-to-convergence -- the shipped solver defaults."""
    engine_net.set_time_integration(2)
    engine_net.set_iteration_tolerance(1.0e-4)


class AlluvialProcess(object):
    """
    Long-profile evolution with the alluvial_core engine and a transport closure.

    Parameters
    ----------
    network : RiverNetwork
        Canonical network carrying ``x, z, Q, B`` (edges) and ``S0`` (head nodes),
        ``x_bl``/``z_bl`` (outlet node); optional ``Q_s_0`` (graph attribute).
    closure : TransportClosure
        The physics (e.g. ``GravelClosure`` or ``SandClosure``).
    configure : callable, optional
        ``configure(engine_network)`` run once after the engine is built; default
        BDF2 + iterate-to-convergence.
    """

    reads = ("x", "z", "Q", "B", "S0", "x_bl", "z_bl")
    writes = ("z",)

    def __init__(self, network, closure, configure=_default_configure):
        self.network = network
        self.closure = closure
        segs = list(network.segment_ids)
        self._segs = segs

        up = [sorted(network.upstream_segments(s)) for s in segs]
        down = []
        for s in segs:
            d = network.downstream_segment(s)
            down.append([] if d is None else [d])
        x = [network.get_segment_field(s, "x") for s in segs]
        z = [network.get_segment_field(s, "z").copy() for s in segs]
        Q = [network.get_segment_field(s, "Q") for s in segs]
        B = [network.get_segment_field(s, "B") for s in segs]

        heads = sorted(network.head_segments())
        S0 = [network.get_node_field(network.edge_of(h)[0], "S0") for h in heads]
        outlet = network.edge_of(network.mouth_segments()[0])[1]

        enet = _EngineNetwork()
        enet.initialize(
            x_bl=network.get_node_field(outlet, "x_bl"),
            z_bl=network.get_node_field(outlet, "z_bl"),
            S0=None, Q_s_0=None,                 # defer boundary until closure is set
            upstream_segment_IDs=up, downstream_segment_IDs=down,
            x=x, z=z, Q=Q, B=B,
        )
        for seg in enet.segments:                # attach the closure (sets p, k_Qs, ...)
            seg.set_closure(closure)
        # apply the upstream supply *after* the closure, so a flux boundary uses
        # the closure's exponent
        Q_s_0 = network.graph.graph.get("Q_s_0")
        if Q_s_0 is not None:
            enet.set_Qs_input_upstream(Q_s_0=Q_s_0)
        else:
            enet.set_Qs_input_upstream(S0=S0)
        if configure is not None:
            configure(enet)
        enet.get_z_lengths()
        self.engine = enet

    def _pull_z(self):
        """Refresh the engine's ``z`` from the canonical graph."""
        for i, s in enumerate(self._segs):
            self.engine.segments[i].z = self.network.get_segment_field(s, "z").copy()

    def _push_z(self):
        """Write the engine's updated ``z`` back to the canonical graph."""
        for i, s in enumerate(self._segs):
            self.network.set_segment_field(s, "z", self.engine.segments[i].z.copy())

    def step(self, dt, nt=1):
        """Advance the long profile ``nt`` steps of ``dt`` [s] (pull z, evolve, push z)."""
        self._pull_z()
        self.engine.evolve_threshold_width_river_network(nt=nt, dt=dt)
        self._push_z()


class GravelProcess(AlluvialProcess):
    """Gravel-bed long-profile process (noncohesive banks, no form drag).

    Thin preset over :class:`AlluvialProcess` with a :class:`GravelClosure`. Grain
    size ``D`` is optional (needed only to resolve width/depth, not to evolve)."""

    def __init__(self, network, D=None, configure=_default_configure, **closure_kwargs):
        super().__init__(network, GravelClosure(D=D, **closure_kwargs), configure)


class SandProcess(AlluvialProcess):
    """Sand-bed long-profile process (cohesive mud banks + form drag).

    Thin preset over :class:`AlluvialProcess` with a :class:`SandClosure`. Requires
    grain size ``D``, Manning's ``n``, and the critical bank stress
    ``tau_crit_bank``. Use a sloped initial ``z`` (sand is singular at ``S=0``)."""

    def __init__(self, network, D, n, tau_crit_bank,
                 configure=_default_configure, **closure_kwargs):
        super().__init__(
            network,
            SandClosure(D=D, n=n, tau_crit_bank=tau_crit_bank, **closure_kwargs),
            configure)
