"""
The FluvTree network substrate: the topology, and where variables are held on it.

Extracted (not grafted) from GRLP's physics-free network machinery,
``grlp@366fb3e`` (v2.1.0); its history stays in GRLP. See
docs/fluvtree-engine-architecture.md for the architecture and the reasons the
history is not transplanted.

The network generates the *structure* of a river as a directed convergent graph
and **holds** the variables attached to it -- it does not **own** them. Other
modules add, remove, and modify those variables; the network is only where they
live, keyed by the structure:

- **edges are segments (reaches)** and hold along-reach *interior* arrays
  (``x, z, Q, ...``): the reach's interior nodes;
- **nodes are junctions** (channel heads, confluences, the outlet) and hold the
  scalar values at that point.

A reach's two endpoints live on the graph nodes it connects, held once and shared
by every process that touches that junction (the "reach-assembly convention":
``hstack(upstream node, edge interior, downstream node)``).

``x`` is the distance along the river. Where a river is placed on a map, its
nodes may also carry planform coordinates [m], the optional segment fields
``map_x`` and ``map_y`` (and, for base level, the same names on the outlet
node). No solver reads them; they place the river for coupling with gridded
models (``fluvtree.bmi``).

This module knows nothing about sediment transport and owns none of the variables
it holds. Traversal and attach/read/remove access only; a *process* (e.g. the GRLP
adapter) supplies the physics and owns what it places here.
"""

import networkx as nx
import numpy as np


class RiverNetwork(object):
    """
    A directed convergent graph of a river network: the structure that variables
    are attached to. It holds them, keyed by segment and node -- it does not own
    them; the modules that attach a variable own it.

    Node identities are opaque hashables (any networkx node key). Segment
    (reach) identities are integers carried on the edges as the ``seg`` attribute,
    so a segment is addressable independently of which two nodes it happens to
    connect -- topology is fixed, but segment ids never depend on node numbering.
    """

    def __init__(self, graph=None):
        self.graph = nx.DiGraph() if graph is None else graph
        self._rebuild_edge_index()

    # ------------------------------------------------------------------ #
    # Construction
    # ------------------------------------------------------------------ #

    @classmethod
    def from_segment_lists(cls, upstream_segment_IDs, downstream_segment_IDs):
        """
        Build the topology from per-segment upstream/downstream ID lists -- the
        way a GRLP network is specified (see grlp.Network.initialize).

        Segment ``s`` becomes one downstream-directed edge. Its upstream node is a
        channel head (``("source", s)``) if it has no upstream segments, else the
        confluence it flows out of (``("jcn", s)``); its downstream node is the
        outlet (``("outlet",)``) if it has no downstream segment, else the
        confluence named for the segment it flows into (``("jcn", d)``). A
        confluence node is named by the single segment leaving it, so every
        tributary entering it and that outgoing segment share the node.
        """
        n = len(upstream_segment_IDs)
        if len(downstream_segment_IDs) != n:
            raise ValueError("upstream/downstream lists must have equal length")
        G = nx.DiGraph()
        for s in range(n):
            up = upstream_segment_IDs[s]
            down = downstream_segment_IDs[s]
            u = ("jcn", s) if up else ("source", s)
            v = ("jcn", down[0]) if down else ("outlet",)
            G.add_edge(u, v, seg=s)
        return cls(G)

    @classmethod
    def from_arrays(cls, upstream_segment_IDs, downstream_segment_IDs,
                    x, z, Q, B, S0=None, x_bl=None, z_bl=None, Q_s_0=None,
                    water_surface_bl=None):
        """
        Construct a network from explicit per-segment arrays and boundary values.

        The topology comes from the upstream/downstream ID lists (as in
        :meth:`from_segment_lists`); ``x, z, Q, B`` are per-segment interior arrays
        stamped onto the edges; ``x_bl``/``z_bl`` set base level at the outlet
        (``x_bl`` may be left out: one node spacing below the last node). Each
        channel head takes one boundary: a slope ``S0`` (a scalar applied at
        every channel head, or one value per head in ascending head-segment-ID
        order), or a sediment supply ``Q_s_0`` [m3/s], the network's, which
        stands for every head that carries no supply of its own (see
        :meth:`set_Q_s_0`). Given both, a head is overconstrained: the supply is
        used, and the solvers say so (:class:`OverconstrainedHeadWarning`).

        This is the *explicit* constructor: the caller provides the values. Synthetic
        networks belong in ``fluvtree.generate``, DEM/measured loading in an ``io``
        layer -- see docs/DESIGN-structure-and-naming.md.
        """
        if z_bl is None:
            raise TypeError("from_arrays needs z_bl, the bed elevation at base level")
        if S0 is None and Q_s_0 is None:
            raise TypeError("from_arrays needs a boundary at the channel heads: a "
                            "slope S0 or a sediment supply Q_s_0")
        rn = cls.from_segment_lists(upstream_segment_IDs, downstream_segment_IDs)
        for i, s in enumerate(rn.segment_ids):
            # copy, so the graph holds independent arrays: guards against a caller
            # passing aliased arrays (e.g. ``[np.zeros(n)] * k``, which repeats one
            # object) -- otherwise the reaches would share and clobber one another.
            rn.set_segment_field(s, "x", np.array(x[i], dtype=float))
            rn.set_segment_field(s, "z", np.array(z[i], dtype=float))
            rn.set_segment_field(s, "Q", np.array(Q[i], dtype=float))
            rn.set_segment_field(s, "B", np.array(B[i], dtype=float))
        heads = sorted(rn.head_segments())
        if S0 is not None:
            try:
                iter(S0)
                S0_per_head = list(S0)
            except TypeError:
                S0_per_head = [S0] * len(heads)
            for head, _S0 in zip(heads, S0_per_head):
                rn.set_node_field(rn.edge_of(head)[0], "S0", _S0)
        outlet = rn.edge_of(rn.mouth_segments()[0])[1]
        if x_bl is not None:
            rn.set_node_field(outlet, "x_bl", x_bl)
        rn.set_node_field(outlet, "z_bl", z_bl)
        if Q_s_0 is not None:
            rn.graph.graph["Q_s_0"] = Q_s_0
        if isinstance(water_surface_bl, str):
            if water_surface_bl != "normal":
                raise ValueError("water_surface_bl must be an elevation or 'normal'")
            rn.set_normal_flow_bl()
        elif water_surface_bl is not None:
            rn.set_water_surface_bl(water_surface_bl)
        return rn

    # ------------------------------------------------------------------ #
    # Topology
    # ------------------------------------------------------------------ #

    def _rebuild_edge_index(self):
        """Cache seg id -> (u, v). Fixed topology: built once, valid for the run."""
        self._edge_of = {
            d["seg"]: (u, v) for u, v, d in self.graph.edges(data=True)
        }

    @property
    def segment_ids(self):
        """All segment (reach) ids, sorted."""
        return sorted(self._edge_of)

    def edge_of(self, seg):
        """The ``(upstream_node, downstream_node)`` pair carrying segment ``seg``."""
        return self._edge_of[seg]

    def head_segments(self):
        """Segments whose upstream node is a channel head (no inflow)."""
        return [s for s, (u, v) in self._edge_of.items()
                if self.graph.in_degree(u) == 0]

    def mouth_segments(self):
        """Segments whose downstream node is an outlet (no outflow)."""
        return [s for s, (u, v) in self._edge_of.items()
                if self.graph.out_degree(v) == 0]

    def upstream_segments(self, seg):
        """Segments immediately upstream of ``seg`` (its tributaries)."""
        u, _ = self._edge_of[seg]
        return [d["seg"] for _, _, d in self.graph.in_edges(u, data=True)]

    def downstream_segment(self, seg):
        """The single segment immediately downstream, or ``None`` at the outlet.

        Convergent tree: a segment has at most one downstream neighbor.
        """
        _, v = self._edge_of[seg]
        outs = [d["seg"] for _, _, d in self.graph.out_edges(v, data=True)]
        if len(outs) > 1:
            raise ValueError(
                "non-convergent topology: segment %r has %d downstream reaches"
                % (seg, len(outs)))
        return outs[0] if outs else None

    def walk_downstream(self, seg):
        """All segments from ``seg`` to the outlet, inclusive, in flow order."""
        out = [seg]
        nxt = self.downstream_segment(seg)
        while nxt is not None:
            out.append(nxt)
            nxt = self.downstream_segment(nxt)
        return out

    def walk_upstream(self, seg):
        """All segments upstream of (and including) ``seg``, depth-first."""
        out = []

        def _recurse(s):
            out.append(s)
            for up in self.upstream_segments(s):
                _recurse(up)

        _recurse(seg)
        return out

    # ------------------------------------------------------------------ #
    # Variable access (attach / read / remove -- the network holds, not owns)
    # ------------------------------------------------------------------ #

    def set_segment_field(self, seg, name, value):
        """Attach or modify the along-reach interior array ``name`` on segment
        ``seg``. The caller owns the variable; the network only holds it.

        A field that already holds an array of the same shape and type is
        written in place, so the array stays the same object from step to step
        (as a Landlab field does): whoever holds it, a coupled model or a BMI
        pointer, sees the values as they change. A new field, or one of another
        shape or type, holds a copy of ``value``, so that writing in place never
        reaches the caller's array or another field made from it."""
        u, v = self._edge_of[seg]
        held = self.graph.edges[u, v].get(name)
        if (isinstance(held, np.ndarray) and isinstance(value, np.ndarray)
                and held.shape == value.shape and held.dtype == value.dtype):
            if held is not value:
                held[...] = value
            return
        self.graph.edges[u, v][name] = (value.copy() if isinstance(value, np.ndarray)
                                        else value)

    def get_segment_field(self, seg, name):
        """Read the along-reach interior array ``name`` from segment ``seg``."""
        u, v = self._edge_of[seg]
        return self.graph.edges[u, v][name]

    def remove_segment_field(self, seg, name):
        """Remove the along-reach interior array ``name`` from segment ``seg``."""
        u, v = self._edge_of[seg]
        del self.graph.edges[u, v][name]

    # ------------------------------------------------------------------ #
    # The global node order: every segment's interior nodes, one flat array
    # ------------------------------------------------------------------ #

    def node_order(self):
        """
        The global order of the segments' interior nodes: segment by segment in
        :attr:`segment_ids` order, each segment's nodes upstream to downstream,
        as the solvers concatenate them. Returns a list of ``(seg, start,
        length)``: segment ``seg`` holds flat positions ``start`` to ``start +
        length``. Read from each segment's ``x``. The junctions (channel heads,
        confluences, the outlet) hold scalars and have no place in it.
        """
        order, start = [], 0
        for s in self.segment_ids:
            n = len(self.get_segment_field(s, "x"))
            order.append((s, start, n))
            start += n
        return order

    def get_flat_field(self, name):
        """The segment field ``name`` of every segment, concatenated in the
        global node order (:meth:`node_order`): a new array."""
        return np.concatenate([np.asarray(self.get_segment_field(s, name), float)
                               for s, _, _ in self.node_order()])

    def set_flat_field(self, name, values):
        """Split ``values``, one per node in the global node order
        (:meth:`node_order`), and write each segment's share as its segment
        field ``name`` (a copy)."""
        values = np.asarray(values, float)
        order = self.node_order()
        if values.shape != (sum(n for _, _, n in order),):
            raise ValueError("%s: %d values for %d nodes"
                             % (name, values.size, sum(n for _, _, n in order)))
        for s, start, n in order:
            self.set_segment_field(s, name, values[start:start + n].copy())

    def set_node_field(self, node, name, value):
        """Attach or modify the scalar ``name`` on junction ``node``. The caller
        owns the variable; the network only holds it."""
        self.graph.nodes[node][name] = value

    def get_node_field(self, node, name):
        """Read a scalar ``name`` from junction ``node``."""
        return self.graph.nodes[node][name]

    def remove_node_field(self, node, name):
        """Remove the scalar ``name`` from junction ``node``."""
        del self.graph.nodes[node][name]

    # ------------------------------------------------------------------ #
    # Channel heads: a sediment supply or a slope
    # ------------------------------------------------------------------ #

    def head_node(self, seg):
        """The channel head at the top of head segment ``seg``."""
        if seg not in self.head_segments():
            raise ValueError("segment %r does not start at a channel head" % (seg,))
        return self.edge_of(seg)[0]

    def set_Q_s_0(self, Q_s_0, head=None):
        """Sediment supply [m3/s] at the channel head of head segment ``head``
        (default: every head), as the node field ``Q_s_0``. The head then
        carries a supply and not a slope: its field ``S0``, if any, is removed.
        Read by the solvers before every step."""
        heads = sorted(self.head_segments()) if head is None else [head]
        for seg in heads:
            node = self.head_node(seg)
            self.set_node_field(node, "Q_s_0", float(Q_s_0))
            self.graph.nodes[node].pop("S0", None)

    # ------------------------------------------------------------------ #
    # Sources and sinks of bed material inside the network
    # ------------------------------------------------------------------ #

    def _rate_on_segments(self, name, rate, seg):
        """Write ``rate`` as the segment field ``name`` on segment ``seg``
        (default: every segment). ``rate``: a scalar; with ``seg`` None, one
        value or array per segment (in ``segment_ids`` order), else one value
        or array for ``seg``; or a function of ``x`` [m]."""
        segs = self.segment_ids if seg is None else [seg]
        for i, s in enumerate(segs):
            x = np.asarray(self.get_segment_field(s, "x"), float)
            if callable(rate):
                value = rate(x)
            elif np.isscalar(rate) or seg is not None:
                value = rate
            else:
                value = rate[i]
            self.set_segment_field(
                s, name, np.broadcast_to(np.asarray(value, float), x.shape).copy())

    def set_source(self, rate, seg=None, channel_fraction=None):
        """Rate of change of bed elevation over the whole valley floor of each
        node [m/s] (positive up; negative, a sink), as the segment field
        ``source``, on segment ``seg`` (default: every segment). ``rate``: a
        scalar, one value or array per segment (or for ``seg``), or a
        function of ``x``. Read by every long-profile solver before every
        step; it adds to any ``uplift`` or ``source_sink`` of a process.

        Where the channel and its floodplain are two stores (the evolving
        channel), ``channel_fraction`` [-] is the share of this material that
        goes to the channel, the rest to the floodplain (the segment field
        ``source_channel_fraction``, in the same forms as ``rate``). The
        channel's bed then rises at ``rate f B / b`` and the floodplain at
        ``rate (1 - f) B / (B - b)`` (``b`` channel width, ``B`` valley
        width). None (default) removes the field: the material is shared by
        width, ``f = b / B``, and both rise at ``rate``. The solvers with one
        store of bed material use ``rate`` alone, which is the mean rise of
        the valley floor whatever the share.

        From a volume rate of sediment delivered to a node, ``V`` [m3/s] of
        grains, the rate is ``V / ((1 - lambda_p) A)``, ``A`` [m2] the area it
        is spread over: here the valley floor of the node, ``B`` times its
        length (:func:`fluvtree.common.rates.elevation_rate`)."""
        self._rate_on_segments("source", rate, seg)
        segs = self.segment_ids if seg is None else [seg]
        if channel_fraction is None:
            for s in segs:
                u, v = self._edge_of[s]
                self.graph.edges[u, v].pop("source_channel_fraction", None)
        else:
            self._rate_on_segments("source_channel_fraction", channel_fraction, seg)

    def set_channel_source(self, rate, seg=None):
        """Rate of rise of the channel bed from material added to the channel
        alone [m/s] (negative: taken from it), as the segment field
        ``channel_source``, on segment ``seg`` (default: every segment), in
        the forms of :meth:`set_source`. Used by the evolving channel, where a
        cell with no channel spreads it over the valley floor (it rises at
        ``rate b / B``). A volume rate of grains ``V`` [m3/s] delivered to the
        channel of a node is ``V / ((1 - lambda_p) b L)``, ``L`` the node's
        length."""
        self._rate_on_segments("channel_source", rate, seg)

    def set_floodplain_source(self, rate, seg=None):
        """Rate of rise of the floodplain from material added to the
        floodplain alone [m/s] (negative: taken from it), as the segment field
        ``floodplain_source``, on segment ``seg`` (default: every segment), in
        the forms of :meth:`set_source`. Used by the evolving channel, where a
        cell with no channel spreads it over the valley floor (it rises at
        ``rate (B - b) / B``). A volume rate of grains ``V`` [m3/s] delivered
        to the floodplain of a node is ``V / ((1 - lambda_p) (B - b) L)``,
        ``L`` the node's length."""
        self._rate_on_segments("floodplain_source", rate, seg)

    # ------------------------------------------------------------------ #
    # Base level: the boundary at the outlet
    # ------------------------------------------------------------------ #

    def outlet_node(self):
        """The node at the downstream end of the network, which carries base
        level."""
        return self.edge_of(self.mouth_segments()[0])[1]

    def set_x_bl(self, x_bl):
        """Position of base level along the river [m]."""
        self.set_node_field(self.outlet_node(), "x_bl", float(x_bl))

    def set_z_bl(self, z_bl):
        """Bed elevation at base level [m]: where the valley floor ends."""
        self.set_node_field(self.outlet_node(), "z_bl", float(z_bl))

    def set_water_surface_bl(self, elevation):
        """Water-surface elevation at base level [m]: a lake, a sea, or the
        stage of the river below. Read by the processes that solve for a
        backwater."""
        self.set_node_field(self.outlet_node(), "water_surface_bl", float(elevation))

    def set_normal_flow_bl(self):
        """Normal flow at base level: the water surface there is that of
        uniform flow in the last reach, and no backwater enters from below."""
        self.set_node_field(self.outlet_node(), "water_surface_bl", "normal")

    # ------------------------------------------------------------------ #
    # Lakes: standing water behind an outlet, under normal flow
    # ------------------------------------------------------------------ #

    def add_lake(self, outlet):
        """Add a lake held behind the node ``outlet = (segment, node index)``
        (the sill), its level the bed elevation of that node at every step
        (:class:`fluvtree.lake.Lake`). Kept in the graph attribute ``lakes``
        and read by the finite-volume solver before every step. Returns the
        Lake."""
        from fluvtree.lake import Lake
        seg, index = outlet
        n = len(self.get_segment_field(seg, "x"))
        if not -n <= int(index) < n:
            raise ValueError("segment %r has %d nodes: no node %r" % (seg, n, index))
        lake = Lake((seg, int(index) % n))
        self.graph.graph.setdefault("lakes", []).append(lake)
        return lake

    @property
    def lakes(self):
        """The lakes on the network (:meth:`add_lake`), a list (empty if none)."""
        return list(self.graph.graph.get("lakes", ()))

    def remove_lake(self, lake):
        """Remove ``lake`` from the network."""
        self.graph.graph["lakes"].remove(lake)

    def reach_profile(self, seg, name):
        """
        Assemble the full profile of field ``name`` over reach ``seg``:
        ``hstack(upstream node, edge interior, downstream node)`` -- the
        reach-assembly convention. Endpoint values come from the shared nodes.
        """
        u, v = self._edge_of[seg]
        return np.hstack((
            [self.graph.nodes[u][name]],
            self.graph.edges[u, v][name],
            [self.graph.nodes[v][name]],
        ))
