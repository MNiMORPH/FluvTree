"""
What every long-profile solver on the shared network has in common.

A long-profile solver evolves bed elevation ``z`` on a :class:`RiverNetwork` from a
sediment balance. However it discretizes that balance, it reads the same things off
the network -- per-segment arrays ``x, z, Q, B``, the topology, the head and outlet
boundaries -- conserves stored sediment volume through the same valley-storage
geometry (``fluvtree.valley``), and steps in time with the same second-order BDF2
history (its weights, and the numerics that know no physics, are in
:mod:`fluvtree.solvers.engine`). This base class holds that common part and no
discretization:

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

from fluvtree.solvers.engine import bdf2_weights
from fluvtree.valley import RectangularValley


class OverconstrainedHeadWarning(UserWarning):
    """A channel head carries both a sediment supply ``Q_s_0`` and a slope
    ``S0``. It needs one: the supply is used."""


class DischargeContinuityWarning(UserWarning):
    """The discharge below a junction is not the sum of the discharges that
    arrive there."""


class UnusedSourceWarning(UserWarning):
    """The network carries a source of bed material for the channel alone or
    the floodplain alone (``channel_source``, ``floodplain_source``), and the
    solver has one store of bed material per cell, with no channel and
    floodplain to give it to: the field is not used."""


#: sources of bed material for one of the two stores of the evolving channel
TWO_STORE_SOURCES = ("channel_source", "floodplain_source")


class LongProfileSolver(object):
    """
    Network access, storage geometry and time-stepping history shared by the
    long-profile solvers.

    Parameters
    ----------
    network : RiverNetwork
        Canonical network carrying per-segment arrays ``x, z, Q, B`` (full node
        arrays, GRLP layout), at each channel head a sediment supply ``Q_s_0``
        [m3/s] or a slope ``S0`` (the network-level ``Q_s_0``, a graph
        attribute, stands for every head that carries no supply of its own),
        and ``x_bl``/``z_bl`` at the outlet.
    closure : TransportClosure
        The transport physics.
    intermittency : float, optional
        Flood intermittency ``I`` (default 1).
    sinuosity : float, optional
        Channel sinuosity (default 1): channel slope = valley slope / sinuosity.
    geometry : ValleyGeometry or RectangularValley, optional
        Valley-storage geometry, flat in the global node order. Default: a
        rectangular valley from the network's own ``B``.

    Topology is fixed, so the index maps are built once at construction. The
    discharge ``Q``, the valley width ``B``, the boundary at each head and base
    level are read from the network before every step (:meth:`_read_reach`,
    :meth:`_read_base_level`): another process may change them between steps.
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

        # Node positions, fixed with the topology.
        self.x = [np.asarray(network.get_segment_field(s, "x"), float) for s in segs]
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

        # Boundaries: at each channel head a supply or a slope, read with the
        # discharge; base level at the outlet.
        outlet_seg = network.mouth_segments()[0]
        outlet_node = network.edge_of(outlet_seg)[1]
        self._mouth = self._pos[outlet_seg]
        self._outlet_node = outlet_node
        self.x_bl = self.z_bl = None
        self._read_base_level()

        # Valley-storage geometry (general, not transport-specific): the solve
        # conserves stored sediment volume V, not elevation z, and recovers z through
        # this geometry. Without one given, a rectangular valley of the network's
        # B, built again where B changes.
        self._geometry_given = geometry
        self._reach_read = None
        self._read_reach()

        # Two-level BDF2 history, persisted across evolve() calls so the scheme
        # engages even when the scheduler advances one step at a time. None until
        # the solver has taken its self-starting first step.
        self._zold2 = None      # z^{n-1}
        self._dt_prev = None    # the previous step's dt (for variable-step weights)
        # what that history was taken under: what was read from the network
        # before the last step, and the bed written after it
        self._read_at_step = None
        self._z_written = None
        # the two-store sources already named in a warning
        self._named_unused = set()

    def _read_reach(self):
        """Discharge ``Q`` [m3/s] and valley width ``B`` [m] of every node, and
        the boundary of each channel head (its supply ``Q_s_0`` [m3/s] or its
        slope ``S0``, None where it has none), as they stand on the network.
        Read before every step and held through it: the forcing at the step's
        end, as the implicit step takes it. Returns whether any of them has changed since
        they were last read; where one has, the junctions are checked and the
        default storage geometry is built again."""
        net = self.network
        Q = [np.array(net.get_segment_field(s, "Q"), float) for s in self._segs]
        B = [np.array(net.get_segment_field(s, "B"), float) for s in self._segs]
        everywhere = net.graph.graph.get("Q_s_0")
        supply, slope = [None] * len(self._segs), [None] * len(self._segs)
        for i, s in enumerate(self._segs):
            if not self._up[i]:                     # channel head
                fields = net.graph.nodes[net.edge_of(s)[0]]
                supply[i] = fields.get("Q_s_0", everywhere)
                slope[i] = fields.get("S0")
                supply[i] = None if supply[i] is None else float(supply[i])
                slope[i] = None if slope[i] is None else float(slope[i])
        read = (b"".join(q.tobytes() for q in Q), b"".join(b.tobytes() for b in B),
                tuple(supply), tuple(slope))
        if read == self._reach_read:
            return False
        self._reach_read = read
        self.Q, self.B = Q, B
        self._Q_s_0_head, self._S0_field = supply, slope
        self._check_reach()
        B_flat = np.concatenate(self.B) if self.B else np.zeros(0)
        self.geometry = (self._geometry_given if self._geometry_given is not None
                         else RectangularValley(B_flat, self.lambda_p))
        return True

    def _check_reach(self):
        """Warnings about the discharge and the heads as just read: a head
        with both a supply and a slope; a junction whose discharge below is
        not the sum of those above (by more than 1e-12 of it); a branch with
        no water where it joins one with water."""
        segs = self._segs
        for i, s in enumerate(segs):
            if self._Q_s_0_head[i] is not None and self._S0_field[i] is not None:
                warnings.warn(
                    "the channel head %r (at the top of segment %r) carries both a "
                    "sediment supply Q_s_0 = %g m3/s and a slope S0 = %g, and needs "
                    "one: the supply is used. Give the head one of the two (a "
                    "network-wide Q_s_0 counts as every head's supply; "
                    "network.set_Q_s_0 writes a supply and removes the slope)."
                    % (self.network.edge_of(s)[0], s, self._Q_s_0_head[i],
                       self._S0_field[i]), OverconstrainedHeadWarning, stacklevel=4)
            if self._up[i]:
                above = sum(self.Q[j][-1] for j in self._up[i])
                below = self.Q[i][0]
                if abs(below - above) > 1e-12 * max(abs(below), abs(above)):
                    warnings.warn(
                        "the discharge below the junction %r (Q = %.12g m3/s, first "
                        "node of segment %r) differs from the sum of the discharges "
                        "arriving there (%.12g m3/s): water is not conserved there."
                        % (self.network.edge_of(s)[0], below, s, above),
                        DischargeContinuityWarning, stacklevel=4)
        # A branch with no water where it joins one that has some cannot follow
        # the junction as it cuts down, and is left hanging above it.
        for i, s in enumerate(segs):
            d = self._segment_below[i]
            if d is not None and self.Q[i][-1] == 0 and self.Q[d][0] != 0:
                warnings.warn(
                    "segment %r carries no water (Q = 0) where it joins segment %r, "
                    "which does: its bed cannot follow the junction and may be left "
                    "hanging above it. A switched-off branch still collects its "
                    "local runoff; consider giving it that discharge."
                    % (s, segs[d]), UserWarning, stacklevel=4)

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

    def supply_from_slope(self, S0, head=None):
        """The sediment supply [m3/s] that a head slope ``S0`` passes at the
        channel head of head segment ``head`` (default: every head), under
        normal flow at the discharge and valley width that the network now
        carries: the supply that this solver would take from a head that holds
        that slope. Returns a dict, head segment -> supply."""
        self._take_reach()
        heads = sorted(self.network.head_segments()) if head is None else [head]
        return {seg: self._supply_at_head_slope(self._pos[seg], float(S0))
                for seg in heads}

    def _pull_z(self):
        """The network's current elevation, one array per segment (copies)."""
        return [np.asarray(self.network.get_segment_field(s, "z"), float).copy()
                for s in self._segs]

    def _push_z(self, Z):
        """Write the solved elevation back onto the network."""
        for si, s in enumerate(self._segs):
            self.network.set_segment_field(s, "z", Z[si].copy())
        self._z_written = np.concatenate([np.asarray(z, float) for z in Z])

    def _restart_where_changed(self, Z, coefficients=None):
        """Before a step, after the network has been read: drop the BDF2 history
        where the problem it was taken in is not the one now solved.

        A forcing changed since the last step keeps the history: the discharge,
        the valley width, a head's supply or slope, base level ``z_bl``, the
        water surface at base level and a source (with rock, the uplift and the
        rock law's discharge too). Each is read before the step and held
        through it, so a value set between calls is the forcing at the step's
        end, as BDF2 takes it (``evolve(base_level=f)`` takes ``f(t + dt)``):
        a forcing set at ``t + dt`` before every step keeps the scheme second
        order. The history is the bed alone, and the stored volume of each of
        its levels is taken again under the forcing now read.

        The history is dropped where the problem itself has changed: the bed
        ``Z`` is not the one the solver last wrote (another process has changed
        it), base level has moved in ``x`` (the outlet cell changes length), a
        node has gained or lost all its water (a branch switched on or off: a
        bed with no water does not move, and BDF2 would move it by its
        history), or ``coefficients`` (one value per node: with rock, its
        erodibility K) have changed. The next step is then the self-starting first-order step,
        as at the start of a run (a multistep method is restarted at a
        discontinuity); BDF2 resumes after it. A K changes where a node's rock
        meets another unit, a jump in the rate of incision: BDF2's three levels
        would straddle the kink in ``z(t)`` that it makes and take the rate
        wrong by a fraction of the jump, which a backward-Euler step from the
        kink does not."""
        read = (self.x_bl, (np.concatenate(self.Q) != 0).tobytes(),
                None if coefficients is None
                else np.asarray(coefficients, float).tobytes())
        if self._zold2 is not None and (
                read != self._read_at_step or self._z_written is None
                or not np.array_equal(np.concatenate(Z), self._z_written)):
            self._zold2, self._dt_prev = None, None
        self._read_at_step = read

    def restart_history(self):
        """Drop the BDF2 history: the next step is the self-starting
        first-order step, and BDF2 resumes after it. Call it where a forcing
        jumps (a source switched on, base level dropped at once, a dam
        removed): a forcing changed between steps is otherwise taken as smooth
        (:meth:`_restart_where_changed`), and BDF2 would extrapolate the bed's
        history across the jump."""
        self._zold2, self._dt_prev = None, None

    def _split(self, flat):
        """A flat node array as a list of per-segment arrays."""
        return [flat[self._starts[si]:self._starts[si] + self._lengths[si]]
                for si in range(len(self._segs))]

    def _flat_rate(self, rates):
        """One array over every node from one value or array per segment."""
        return np.concatenate([np.zeros(L) + np.asarray(r, float)
                               for L, r in zip(self._lengths, rates)])

    def _name_unused_sources(self):
        """Warn, once for each, where the network carries ``channel_source``
        or ``floodplain_source``: this solver has one store of bed material
        per cell, and they belong to the evolving channel, which has two."""
        for name in TWO_STORE_SOURCES:
            if name in self._named_unused:
                continue
            for s in self._segs:
                try:
                    self.network.get_segment_field(s, name)
                except KeyError:
                    continue
                self._named_unused.add(name)
                warnings.warn(
                    "the network carries the field %r (on segment %r), a source of "
                    "bed material for the %s alone. This solver has one store of "
                    "bed material per cell, with no channel and floodplain apart, "
                    "and does not use it; the evolving channel does. A source over "
                    "the whole valley floor is the field 'source' "
                    "(network.set_source)." % (name, s, name.split("_")[0]),
                    UnusedSourceWarning, stacklevel=3)
                break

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
        variable-step BDF2 once a previous step exists and ``dt`` is within
        ``MAX_BDF2_STEP_RATIO`` of it, else the first-order step ``(1, 1, 0)``:
        :func:`fluvtree.solvers.engine.bdf2_weights` on the history kept here."""
        return bdf2_weights(dt, None if self._zold2 is None else self._dt_prev)

    def _advance_clock(self, elapsed):
        """Advance the network clock, as the scheduler expects."""
        self.network.graph.graph["t"] = \
            self.network.graph.graph.get("t", 0.0) + elapsed
