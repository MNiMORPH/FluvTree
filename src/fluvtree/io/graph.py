"""
A rivernetworkx graph as a FluvTree :class:`~fluvtree.network.RiverNetwork`.

rivernetworkx (AW's r.fluvial, ``rivernetworkx/core.py``) holds a river network
as a networkx DiGraph whose nodes are segment ids (``cat``) and an outlet node
(0, GRASS's ``tostream`` convention); edge ``(cat, tostream)`` carries arrays
along the segment, upstream to downstream: ``x``, ``y`` (map coordinates),
``s`` (distance upstream of the outlet), and any sampled quantities (``z``,
``A``, ...). ``build_graph`` moves each segment's first vertex onto node
``cat`` and drops its last vertex, which is the first vertex of the segment
below; on the edge into the outlet the last vertex stays.

FluvTree's layout is the same: a segment owns its nodes, and a confluence is
the first node of the segment below it. So FluvTree segment ``cat`` is node
``cat``'s values followed by the edge's arrays. The last vertex of the mouth
segment (the outlet) is base level, not a segment node.

What FluvTree gets, per segment (fields):

- ``x``: distance along the river, increasing downstream, ``s_max - s`` with
  ``s_max`` the largest ``s`` of any node (a channel head), so the farthest
  head is at 0 and base level at ``x_bl = s_max - s_outlet``;
- ``s``: distance upstream of the outlet, as rivernetworkx computes it;
- ``map_x``, ``map_y``: the vertex map coordinates (the BMI reads them);
- ``z`` and ``A`` (and any other per-vertex array the graph carries, by its
  name: ``z_dem``, ``z_filled``, ``slope``, ...);
- ``raster_cell``: the Landlab node id of the cell holding each node, given a
  :class:`~fluvtree.io.dem.RasterSpec` (``spec``); from a DEM, also
  ``dem_index``, the cell's flat index in the DEM array as read.

and at the outlet node: ``x_bl``, ``z_bl``, ``map_x``, ``map_y``, ``A``,
``raster_cell``. ``Q``, ``B`` and the head boundary (``S0`` or ``Q_s_0``) are the
caller's; they may be given here.

The graph is read only; this module imports neither rivernetworkx nor GRASS.
"""

import warnings

import numpy as np

from fluvtree.network import RiverNetwork

OFFMAP = 0          # rivernetworkx.core.OFFMAP


def _first(v):
    """A node value: rivernetworkx stores a one-element list."""
    if isinstance(v, (list, tuple, np.ndarray)):
        return float(np.asarray(v, dtype=float).ravel()[0])
    return float(v)


def _pick(s, dx, n_min):
    """Indices of the vertices kept along a segment of distances ``s``
    (decreasing downstream): both ends, and between them the vertices nearest
    an even spacing of about ``dx``, at least ``n_min`` where there are."""
    n = s.size
    if dx is None or n <= 2:
        return np.arange(n)
    L = s[0] - s[-1]
    k = max(int(round(L / float(dx))) + 1, n_min, 2)
    if k >= n:
        return np.arange(n)
    targets = np.linspace(s[0], s[-1], k)
    idx = np.unique(np.argmin(np.abs(s[:, None] - targets[None, :]), axis=0))
    while idx.size < min(k, n):        # two targets took one vertex: add the
        gaps = np.diff(s[idx])         # midpoint of the longest gap
        j = int(np.argmin(gaps))       # (s decreases: most negative = longest)
        mid = 0.5 * (s[idx[j]] + s[idx[j + 1]])
        inside = np.arange(idx[j] + 1, idx[j + 1])
        if inside.size == 0:
            break
        idx = np.sort(np.r_[idx, inside[np.argmin(np.abs(s[inside] - mid))]])
    return idx


def from_rivernetworkx(G, spec=None, dx=None, mouth=None, Q=None, B=None,
                       S0=None, Q_s_0=None, outlet=OFFMAP):
    """
    A :class:`~fluvtree.network.RiverNetwork` from a rivernetworkx graph.

    ``spec``: a :class:`~fluvtree.io.dem.RasterSpec`, for ``raster_cell``.
    ``dx`` [m]: keep vertices about ``dx`` apart along each segment (both ends
    always; confluence segments at least 3 nodes and their tributaries at least
    2, FluvTree's minimum, where the segment has them); None keeps every vertex.
    ``mouth``: the ``cat`` of the segment that reaches the outlet, needed when
    several leave the map; the network is what drains to it. ``Q``, ``B``: a
    number, or a function of drainage area ``A`` [m2] returning the value per
    node (e.g. ``Q=lambda A: 2e-8 * A``); None leaves them unset. ``S0``,
    ``Q_s_0``: the head boundary, as :meth:`RiverNetwork.from_arrays`.
    """
    mouths = [u for u, _ in G.in_edges(outlet)]
    if mouth is None:
        if len(mouths) != 1:
            raise ValueError("%d segments leave the map (%s): name the one to keep "
                             "with mouth=" % (len(mouths), sorted(mouths)))
        mouth = mouths[0]
    elif mouth not in mouths:
        raise ValueError("segment %r does not leave the map" % (mouth,))
    import networkx as nx
    cats = sorted(nx.ancestors(G, mouth) | {mouth})
    down = {c: next(iter(G.successors(c))) for c in cats}
    # FluvTree segment ids 0..n-1, in cat order
    sid = {c: i for i, c in enumerate(cats)}
    upstream_ids = [[sid[u] for u in sorted(G.predecessors(c))] for c in cats]
    downstream_ids = [[] if down[c] == outlet else [sid[down[c]]] for c in cats]

    edge0 = G.edges[mouth, outlet]
    reserved = {"x", "y", "s", "s_upstream", "s_downstream", "cat"}
    names = [k for k, v in edge0.items()
             if k not in reserved and np.ndim(v) == 1]
    # per segment, in FluvTree layout (node value, then the edge's arrays)
    seg = {}
    bl = {}
    for c in cats:
        e = G.edges[c, down[c]]
        nd = G.nodes[c]
        arr = {}
        for k in ["x", "y", "s"] + names:
            arr[k] = np.r_[_first(nd[k]), np.asarray(e[k], dtype=float)]
        if down[c] == outlet:                   # the outlet vertex: base level
            for k in arr:
                bl[k] = float(arr[k][-1])
                arr[k] = arr[k][:-1]
        seg[c] = arr
    n_up = {c: len(upstream_ids[sid[c]]) for c in cats}
    for c in cats:
        need = 3 if n_up[c] > 1 else 2 if down[c] != outlet and n_up[down[c]] > 1 else 1
        keep = _pick(seg[c]["s"], dx, need)
        seg[c] = {k: v[keep] for k, v in seg[c].items()}

    s_max = max(float(seg[c]["s"].max()) for c in cats)
    rn = RiverNetwork.from_segment_lists(upstream_ids, downstream_ids)
    for c in cats:
        i = sid[c]
        a = seg[c]
        rn.set_segment_field(i, "x", s_max - a["s"])
        rn.set_segment_field(i, "s", a["s"].copy())
        rn.set_segment_field(i, "map_x", a["x"].copy())
        rn.set_segment_field(i, "map_y", a["y"].copy())
        for k in names:
            v = a[k].astype(np.int64) if k == "dem_index" else a[k].copy()
            rn.set_segment_field(i, k, v)
        if spec is not None:
            rn.set_segment_field(i, "raster_cell", spec.landlab_node(
                spec.dem_index_of(a["x"], a["y"])))
        rn.graph.edges[rn.edge_of(i)]["cat"] = c
    out = rn.outlet_node()
    rn.set_node_field(out, "x_bl", s_max - bl["s"])
    rn.set_node_field(out, "map_x", bl["x"])
    rn.set_node_field(out, "map_y", bl["y"])
    if "z" in bl:
        rn.set_node_field(out, "z_bl", bl["z"])
    if "A" in bl:
        rn.set_node_field(out, "A", bl["A"])
    if spec is not None:
        rn.set_node_field(out, "raster_cell", int(spec.landlab_node(
            spec.dem_index_of(bl["x"], bl["y"]))))

    for name, value in (("Q", Q), ("B", B)):
        if value is None:
            continue
        for i in rn.segment_ids:
            A = rn.get_segment_field(i, "A") if callable(value) else None
            v = value(A) if callable(value) else value
            rn.set_segment_field(i, name, np.broadcast_to(
                np.asarray(v, dtype=float), (len(rn.get_segment_field(i, "x")),)).copy())
    if S0 is not None:
        heads = sorted(rn.head_segments())
        S0_list = list(S0) if np.ndim(S0) else [S0] * len(heads)
        for h, v in zip(heads, S0_list):
            rn.set_node_field(rn.edge_of(h)[0], "S0", v)
    if Q_s_0 is not None:
        rn.graph.graph["Q_s_0"] = Q_s_0

    short = check_segment_lengths(rn)
    if short:
        warnings.warn("%d segments too short for FluvTree's confluence cell "
                      "(check_segment_lengths lists them), e.g. %s"
                      % (len(short), "; ".join(short[:3])))
    return rn


def check_segment_lengths(rn):
    """FluvTree's minimum lengths (DiffusionSolver._check_confluence_sizes): a
    confluence segment needs at least 3 nodes, each tributary into it 2. Returns
    the violations as text, empty when there are none."""
    out = []
    for s in rn.segment_ids:
        ups = rn.upstream_segments(s)
        if len(ups) > 1:
            n = len(rn.get_segment_field(s, "x"))
            if n < 3:
                out.append("confluence segment %d has %d nodes" % (s, n))
            for u in ups:
                m = len(rn.get_segment_field(u, "x"))
                if m < 2:
                    out.append("tributary %d into %d has %d node" % (u, s, m))
    return out
