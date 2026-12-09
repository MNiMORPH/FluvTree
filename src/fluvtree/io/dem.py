"""
A FluvTree network from a DEM: D8 routing, channels above a drainage-area
threshold, segments split at confluences, as rivernetworkx edge records.

The path is DEM -> routing (:mod:`fluvtree.io.routing`, richdem by default) ->
rivernetworkx edge records (:func:`stream_records`) -> a rivernetworkx graph
(``rivernetworkx.build_graph``) -> a :class:`~fluvtree.network.RiverNetwork`
(:func:`fluvtree.io.graph.from_rivernetworkx`). The last two steps are the
same for a network from GRASS (``r.watershed -s``, ``r.stream.extract``,
``v.stream.network``, ``rivernetworkx.grass_io.build_network``), so the tool
that routes the DEM is a choice and the FluvTree network is made one way.

rasterio (reading a GeoTIFF), richdem (routing) and rivernetworkx (the graph)
are imported where used: FluvTree does not depend on them.
"""

import numpy as np

from fluvtree.io.routing import route


class RasterSpec(object):
    """
    Where a north-up raster with square cells lies on the map: ``shape``
    (nrows, ncols), ``west`` and ``north`` (the outer edges) and ``cell`` (the
    cell size). Cell centers are the nodes of a Landlab ``RasterModelGrid``
    built from :meth:`landlab_kwargs`.

    Two flat indices: the *DEM index* ``row * ncols + col`` with row 0 the
    northern row (the order a GeoTIFF is read), and the *Landlab node id*, with
    row 0 the southern row (Landlab's order). FluvTree's ``raster_cell`` field
    holds the Landlab node id.
    """

    def __init__(self, shape, west, north, cell):
        self.shape = (int(shape[0]), int(shape[1]))
        self.west = float(west)
        self.north = float(north)
        self.cell = float(cell)

    @classmethod
    def from_transform(cls, shape, transform):
        """From an affine (rasterio) transform; it must be north-up with square cells."""
        a, b, c, d, e, f = (transform.a, transform.b, transform.c,
                            transform.d, transform.e, transform.f)
        if b != 0 or d != 0 or a <= 0 or e != -a:
            raise ValueError("the raster must be north-up with square cells "
                             "(transform %r)" % (transform,))
        return cls(shape, c, f, a)

    def center_of(self, dem_index):
        """Map ``(x, y)`` of the centers of cells given by DEM index."""
        row, col = np.divmod(np.asarray(dem_index, dtype=np.int64), self.shape[1])
        return (self.west + (col + 0.5) * self.cell,
                self.north - (row + 0.5) * self.cell)

    def dem_index_of(self, x, y):
        """DEM index of the cell holding each point; -1 off the raster."""
        col = np.floor((np.asarray(x, float) - self.west) / self.cell).astype(np.int64)
        row = np.floor((self.north - np.asarray(y, float)) / self.cell).astype(np.int64)
        ok = (row >= 0) & (row < self.shape[0]) & (col >= 0) & (col < self.shape[1])
        return np.where(ok, row * self.shape[1] + col, -1)

    def landlab_node(self, dem_index):
        """Landlab node id of cells given by DEM index."""
        row, col = np.divmod(np.asarray(dem_index, dtype=np.int64), self.shape[1])
        return (self.shape[0] - 1 - row) * self.shape[1] + col

    def landlab_kwargs(self):
        """Keyword arguments of a Landlab ``RasterModelGrid`` whose nodes are
        these cell centers. A field on it is ``np.flipud(array).ravel()``."""
        south = self.north - self.shape[0] * self.cell
        return dict(shape=self.shape, xy_spacing=self.cell,
                    xy_of_lower_left=(self.west + 0.5 * self.cell,
                                      south + 0.5 * self.cell))


def read_dem(path, band=1):
    """
    A GeoTIFF (or any raster rasterio reads) as ``(z, RasterSpec)``; no-data
    cells become NaN. Needs rasterio.
    """
    try:
        import rasterio
    except ImportError as err:
        raise ImportError("read_dem needs rasterio") from err
    with rasterio.open(path) as src:
        z = src.read(band).astype(float)
        if src.nodata is not None:
            z[z == src.nodata] = np.nan
        spec = RasterSpec.from_transform(z.shape, src.transform)
    return z, spec


def stream_records(receivers, area, spec, outlet, area_threshold, **fields):
    """
    The channels that drain to ``outlet`` with drainage area at or above
    ``area_threshold`` [m2], as rivernetworkx edge records, one per segment.

    A segment runs from a channel head (a channel cell with no channel cell
    draining into it) or a confluence (one with two or more) down to the next
    confluence or the outlet, and its vertices include that downstream cell,
    which it shares with the segment below (GRASS ``r.stream.extract`` lines do
    the same; ``rivernetworkx.build_graph`` moves each segment's first vertex
    onto its node and drops the shared last one). The segment that reaches the
    outlet has ``tostream`` 0 and keeps the outlet cell as its last vertex.

    ``receivers``, ``area``: flat DEM-index receivers and drainage area (from
    :func:`fluvtree.io.routing.route`, or any tool, as long as area grows
    downstream); ``spec``: the :class:`RasterSpec`; ``outlet``: ``(x, y)``,
    the outlet is the cell that holds the point (no snapping: pick the point on
    the channel); ``fields``: 2-D or flat arrays sampled at every vertex
    (``z=...``). Each record also carries ``dem_index``.
    """
    rcv = np.asarray(receivers, dtype=np.int64)
    A = np.asarray(area, dtype=float)
    n = rcv.size
    o = int(spec.dem_index_of(outlet[0], outlet[1]))
    if o < 0:
        raise ValueError("the outlet %r is off the raster" % (tuple(outlet),))
    if area_threshold is None:
        raise TypeError("give area_threshold [m2]: the drainage area at which "
                        "channels begin")
    with np.errstate(invalid="ignore"):
        chan = A >= float(area_threshold)
    if not chan[o]:
        raise ValueError("the outlet cell drains %.6g m2, below area_threshold %.6g m2"
                         % (A[o], area_threshold))
    # channel cells that drain to the outlet: upstream search from it
    src = np.flatnonzero(chan & (rcv != np.arange(n)))
    dst = rcv[src]
    keep = chan[dst]
    src, dst = src[keep], dst[keep]
    order = np.argsort(dst, kind="stable")
    src, dst = src[order], dst[order]
    start = np.searchsorted(dst, np.arange(n))
    stop = np.searchsorted(dst, np.arange(n), side="right")
    in_net = np.zeros(n, dtype=bool)
    in_net[o] = True
    front = np.array([o])
    while front.size:
        nxt = np.concatenate([src[start[c]:stop[c]] for c in front])
        in_net[nxt] = True
        front = nxt
    ndonor = np.zeros(n, dtype=np.int64)
    net_src = src[in_net[src]]
    np.add.at(ndonor, rcv[net_src], 1)
    if ndonor[o] > 1:
        raise ValueError("%d channels meet at the outlet cell; FluvTree needs one "
                         "mouth segment: put the outlet one cell downstream"
                         % ndonor[o])
    cells = np.flatnonzero(in_net)
    starts = cells[(ndonor[cells] != 1) & (cells != o)]
    cat_of_start = {int(c): k + 1 for k, c in enumerate(starts)}
    flat = {name: np.asarray(v).ravel() for name, v in fields.items()}
    records = []
    for c0 in starts:
        path = [int(c0)]
        c = int(rcv[c0])
        while c != o and c not in cat_of_start:
            path.append(c)
            c = int(rcv[c])
        path.append(c)                          # the shared downstream vertex
        path = np.array(path, dtype=np.int64)
        x, y = spec.center_of(path)
        rec = dict(cat=cat_of_start[int(c0)],
                   tostream=0 if c == o else cat_of_start[c],
                   x=x, y=y, A=A[path], dem_index=path.astype(float))
        for name, v in flat.items():
            rec[name] = v[path].astype(float)
        records.append(rec)
    return records


def outlet_on_path(receivers, spec, head, mouth):
    """
    The map ``(x, y)`` of the outlet cell found the way
    MississippiBedrockTopography scripts/52 and 65 found it: follow the
    receivers down from the cell holding ``head`` and take the cell of that
    path nearest the point ``mouth``. Use it when the mapped mouth does not lie
    on the routed channel (on a flat floodplain the D8 path can miss it by a
    few cells; the cell of largest area near the mouth can belong to the
    trunk river instead, scripts/52's note).
    """
    rcv = np.asarray(receivers, dtype=np.int64)
    i = int(spec.dem_index_of(head[0], head[1]))
    if i < 0:
        raise ValueError("the head %r is off the raster" % (tuple(head),))
    path = [i]
    while rcv[i] != i:
        i = int(rcv[i])
        path.append(i)
    x, y = spec.center_of(np.array(path))
    j = int(np.argmin(np.hypot(x - mouth[0], y - mouth[1])))
    return float(x[j]), float(y[j])


def network_from_dem(dem, outlet, area_threshold, spec=None, dx=None,
                     fill="richdem", directions=None, z=None,
                     routing=None, **kwargs):
    """
    A :class:`~fluvtree.network.RiverNetwork` of the channels of a DEM that
    drain to ``outlet``.

    ``dem``: a path (read with rasterio) or a 2-D array with ``spec`` (a
    :class:`RasterSpec`); NaN is no data. ``outlet``: ``(x, y)`` in the DEM's
    map coordinates; the cell that holds it is base level. ``area_threshold``
    [m2]: channels begin where drainage area reaches it (no default: AW's
    choice). ``dx`` [m]: node spacing along each segment, nodes taken at
    cells (None: every cell). ``fill``, ``directions``: the routing
    (:func:`fluvtree.io.routing.route`; fill default richdem Priority-Flood +
    epsilon; ``directions``, ``"richdem"`` or ``"slope"``, has no default: AW's
    choice). ``routing``: ``(zf, receivers, area)`` from another tool, in
    place of routing here (then ``directions`` is not used). ``z`` (no
    default: AW's choice): the bed elevation FluvTree gets, ``"filled"`` (the
    routed surface: every node drains downhill) or ``"dem"`` (the DEM as
    given: pits and road fills stay); both are kept as the fields
    ``z_filled`` and ``z_dem``.

    The other keyword arguments go to
    :func:`fluvtree.io.graph.from_rivernetworkx` (``Q``, ``B``, ``S0``,
    ``Q_s_0``). Needs rivernetworkx (AW's r.fluvial), and richdem unless
    ``routing`` is given.
    """
    try:
        import rivernetworkx as rnx
    except ImportError as err:
        raise ImportError("network_from_dem needs rivernetworkx "
                          "(r.fluvial: pip install -e <r.fluvial checkout>)") from err
    from fluvtree.io.graph import from_rivernetworkx
    if isinstance(dem, str):
        zd, spec = read_dem(dem)
    else:
        if spec is None:
            raise TypeError("an array DEM needs spec, a RasterSpec")
        zd = np.asarray(dem, dtype=float)
    if routing is None:
        routing = route(zd, spec.cell, fill=fill, directions=directions)
    zf, rcv, area = routing
    if z not in ("filled", "dem"):
        raise ValueError("z must be 'filled' or 'dem', not %r" % (z,))
    zfl = np.asarray(zf, dtype=float)
    records = stream_records(rcv, area, spec, outlet, area_threshold,
                             z=zfl if z == "filled" else zd,
                             z_filled=zfl, z_dem=zd)
    G = rnx.build_graph(records)
    return from_rivernetworkx(G, spec=spec, dx=dx, **kwargs)
