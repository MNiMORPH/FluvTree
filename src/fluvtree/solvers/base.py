"""
What every long-profile solver on the shared network has in common.

A long-profile solver evolves bed elevation ``z`` on a :class:`RiverNetwork` from a
sediment balance. However it discretizes that balance, it reads the same things off
the network -- per-segment arrays ``x, z, Q, B``, the topology, the head and outlet
boundaries -- conserves stored sediment volume through the same valley-storage
geometry (``fluvtree.valley``), and steps in time with the same second-order BDF2
history. This base class holds that common part and no discretization:

- :class:`~fluvtree.solvers.diffusion.DiffusionSolver` -- finite differences on the
  Exner equation with the power law ``Q_s = k_Qs I Q S**p`` substituted and expanded
  (GRLP and SRLP, and the equation behind their analytical solutions);
- :class:`~fluvtree.solvers.finite_volume.FiniteVolumeSolver` -- the Exner balance
  in conservative (flux) form, for any closure and for channels confined by their
  valley.

See docs/DESIGN-general-width.md.
"""

import warnings

import numpy as np

from fluvtree.valley import RectangularValley


class LongProfileSolver(object):
    """
    Network access, storage geometry and time-stepping history shared by the
    long-profile solvers.

    Parameters
    ----------
    network : RiverNetwork
        Canonical network carrying per-segment arrays ``x, z, Q, B`` (full node
        arrays, GRLP layout) and node boundaries ``S0`` (channel heads),
        ``x_bl``/``z_bl`` (outlet); optional network-level ``Q_s_0`` (graph
        attribute) sets the upstream sediment supply instead of ``S0``.
    closure : TransportClosure
        The transport physics.
    intermittency : float, optional
        Flood intermittency ``I`` (default 1).
    sinuosity : float, optional
        Channel sinuosity (default 1): channel slope = valley slope / sinuosity.
    geometry : ValleyGeometry or RectangularValley, optional
        Valley-storage geometry, flat in the global node order. Default: a
        rectangular valley from the network's own ``B``.

    Topology is fixed, so the index maps are built once at construction. Only ``z``
    changes during a solve.
    """

    def __init__(self, network, closure, intermittency=1.0, sinuosity=1.0,
                 geometry=None):
        self.network = network
        self.closure = closure
        self.lambda_p = float(closure.lambda_p)
        self.intermittency = float(intermittency)
        self.sinuosity = float(sinuosity)

        segs = list(network.segment_ids)
        self._segs = segs
        self._pos = {s: i for i, s in enumerate(segs)}   # seg id -> position

        # Constant-in-time reach state: references into the network's own arrays.
        self.x = [np.asarray(network.get_segment_field(s, "x"), float) for s in segs]
        self.Q = [np.asarray(network.get_segment_field(s, "Q"), float) for s in segs]
        self.B = [np.asarray(network.get_segment_field(s, "B"), float) for s in segs]
        self._lengths = [len(xi) for xi in self.x]

        # Global node ordering: segment by segment, as in GRLP's assembler.
        self._starts = np.cumsum([0] + self._lengths)[:-1]
        self._n = int(np.sum(self._lengths))

        # Topology, resolved to positions in the segment list.
        self._up = [sorted(self._pos[u] for u in network.upstream_segments(s))
                    for s in segs]
        self._down = []
        for s in segs:
            d = network.downstream_segment(s)
            self._down.append(None if d is None else self._pos[d])
        # (kept under its own name: a solver may use ``_down`` for its nodes)
        self._segment_below = list(self._down)

        # Boundaries: the network-level sediment supply (if any), the head slope
        # S0 per channel head (if any), and base level at the outlet.
        self._Q_s_0 = network.graph.graph.get("Q_s_0")
        self._S0_field = [None] * len(segs)
        for i, s in enumerate(segs):
            if not self._up[i]:                     # channel head
                try:
                    self._S0_field[i] = float(
                        network.get_node_field(network.edge_of(s)[0], "S0"))
                except KeyError:
                    pass
        outlet_seg = network.mouth_segments()[0]
        outlet_node = network.edge_of(outlet_seg)[1]
        self._mouth = self._pos[outlet_seg]
        self._outlet_node = outlet_node
        self.x_bl = self.z_bl = None
        self._read_base_level()

        # A branch with no water where it joins one that has some cannot follow
        # the junction as it cuts down, and is left hanging above it.
        for i, s in enumerate(segs):
            d = self._down[i]
            if d is not None and self.Q[i][-1] == 0 and self.Q[d][0] != 0:
                warnings.warn(
                    "segment %r carries no water (Q = 0) where it joins segment %r, "
                    "which does: its bed cannot follow the junction and may be left "
                    "hanging above it. A switched-off branch still collects its "
                    "local runoff; consider giving it that discharge."
                    % (s, segs[d]), UserWarning, stacklevel=3)

        # Valley-storage geometry (general, not transport-specific): the solve
        # conserves stored sediment volume V, not elevation z, and recovers z through
        # this geometry.
        B_flat = np.concatenate(self.B) if self.B else np.zeros(0)
        self.geometry = (geometry if geometry is not None
                         else RectangularValley(B_flat, self.lambda_p))

        # Two-level BDF2 history, persisted across evolve() calls so the scheme
        # engages even when the scheduler advances one step at a time. None until
        # the solver has taken its self-starting first step.
        self._zold2 = None      # z^{n-1}
        self._dt_prev = None    # the previous step's dt (for variable-step weights)

    def _read_base_level(self):
        """Base level as it stands on the network: the bed elevation ``z_bl``
        [m] and the position ``x_bl`` [m] of the outlet node (None where none
        is given: one node spacing below the last node). Read before every
        step, so that base level may move in x and in z during a run. Returns
        whether its position has changed since it was last read."""
        node = self._outlet_node
        self.z_bl = float(self.network.get_node_field(node, "z_bl"))
        try:
            x_bl = float(self.network.get_node_field(node, "x_bl"))
        except KeyError:
            x_bl = None
        moved = x_bl != self.x_bl
        self.x_bl = x_bl
        return moved

    def _pull_z(self):
        """The network's current elevation, one array per segment (copies)."""
        return [np.asarray(self.network.get_segment_field(s, "z"), float).copy()
                for s in self._segs]

    def _push_z(self, Z):
        """Write the solved elevation back onto the network."""
        for si, s in enumerate(self._segs):
            self.network.set_segment_field(s, "z", Z[si].copy())

    def _split(self, flat):
        """A flat node array as a list of per-segment arrays."""
        return [flat[self._starts[si]:self._starts[si] + self._lengths[si]]
                for si in range(len(self._segs))]

    def _static_source_rate(self, source_rate=None):
        """Static per-node source [m/s], one array or scalar per segment: the
        optional graph ``source`` field plus the optional ``source_rate`` argument
        (a scalar broadcast to all nodes, or a per-segment list)."""
        out = []
        for si, s in enumerate(self._segs):
            try:
                r = np.asarray(self.network.get_segment_field(s, "source"), float)
            except KeyError:
                r = 0.0
            if source_rate is not None:
                r = r + (source_rate if np.isscalar(source_rate)
                         else np.asarray(source_rate[si], float))
            out.append(r)
        return out

    def _bdf2_weights(self, dt):
        """``(a, b, c)`` of ``a y^{n+1} - b y^n + c y^{n-1}`` for a step ``dt``:
        variable-step BDF2 once a previous step exists, else the self-starting
        first-order step ``(1, 1, 0)``."""
        if self._zold2 is None:
            return 1.0, 1.0, 0.0
        w = dt / self._dt_prev
        return (1.0 + 2.0 * w) / (1.0 + w), 1.0 + w, w * w / (1.0 + w)

    def _advance_clock(self, elapsed):
        """Advance the network clock, as the scheduler expects."""
        self.network.graph.graph["t"] = \
            self.network.graph.graph.get("t", 0.0) + elapsed
