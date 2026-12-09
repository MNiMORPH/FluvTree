"""
D8 flow routing on a raster: depression filling, receivers and drainage area.

Imports numpy alone at the top; the routing libraries (richdem, fastscapelib)
are imported inside the functions that use them, so FluvTree does not depend on
them. The routing is separate from the network extraction
(:mod:`fluvtree.io.dem`), so receivers from any tool (GRASS ``r.watershed -s``,
LSDTopoTools, Landlab's FlowAccumulator, fastscapelib) can be turned into a
network the same way.

Array conventions: ``z`` is a 2-D array in the order a GeoTIFF is read, row 0
the northern edge; a flat index is ``row * ncols + col`` in that order (the
"DEM index"). A cell that drains nowhere (an outlet on the edge, a no-data
cell, an unfilled pit) is its own receiver.
"""

import numpy as np

# the eight neighbors, (drow, dcol)
_NEIGHBORS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def fill_depressions(z, method="richdem"):
    """
    The surface with every closed depression filled so that each cell drains.

    ``method``:

    - ``"richdem"`` -- ``richdem.FillDepressions(epsilon=True)``: Priority-Flood
      (Barnes et al. 2014) with an epsilon gradient on the filled flats, so
      every cell has a strictly lower neighbor and drains to the edge or to
      no data (the method of MississippiBedrockTopography scripts/52 and 40);
    - ``"none"`` -- ``z`` as given (a surface already conditioned).

    No-data cells (non-finite ``z``) stay non-finite in the result.
    """
    z = np.asarray(z, dtype=float)
    nodata = ~np.isfinite(z)
    if method == "none":
        return z.copy()
    if method != "richdem":
        raise ValueError("fill method must be 'richdem' or 'none', not %r" % (method,))
    try:
        import richdem as rd
    except ImportError as err:                       # optional dependency
        raise ImportError(
            "fill_depressions(method='richdem') needs richdem "
            "(conda install -c conda-forge richdem)") from err
    nd = -9999.0 if not np.any(z == -9999.0) else float(np.nanmin(z) - 1e6)
    zz = np.where(nodata, nd, z)
    r = rd.rdarray(zz, no_data=nd)
    r.geotransform = (0.0, 1.0, 0.0, 0.0, 0.0, -1.0)  # filling does not use it
    fill = getattr(rd, "fill_depressions", None) or rd.FillDepressions
    zf = np.array(fill(r, epsilon=True, in_place=False), dtype=float)
    zf[nodata] = np.nan
    return zf


def d8_receivers(zf, open_boundary=True):
    """
    D8 steepest-descent receivers on ``zf``: each cell drains to the neighbor
    with the largest drop per unit distance (diagonals at sqrt(2) cells), ties
    to the first in the order NW, N, NE, W, E, SW, S, SE. A cell with no lower
    neighbor, and every no-data cell, is its own receiver; flow never enters a
    no-data cell. Returns flat DEM indices, int64.

    ``open_boundary`` (True): every cell on the grid's edge or beside a no-data
    cell is an outlet (its own receiver), as Priority-Flood fills (the edge is
    where the filled surface drains) and as fastscapelib's FIXED_VALUE border
    routes. False: edge cells drain inward where a neighbor is lower (the rule
    of MississippiBedrockTopography scripts/52_whitewater_basin_outline.py:44-57).
    """
    zf = np.asarray(zf, dtype=float)
    nr, nc = zf.shape
    valid = np.isfinite(zf)
    idx = np.arange(nr * nc, dtype=np.int64).reshape(nr, nc)
    rcv = idx.copy()
    best = np.zeros((nr, nc))
    zp = np.pad(np.where(valid, zf, np.inf), 1, constant_values=np.inf)
    ip = np.pad(idx, 1, constant_values=-1)
    vp = np.pad(valid, 1, constant_values=False)
    beside_gap = np.zeros((nr, nc), dtype=bool)
    for dr, dc in _NEIGHBORS:
        zn = zp[1 + dr:1 + dr + nr, 1 + dc:1 + dc + nc]
        beside_gap |= ~vp[1 + dr:1 + dr + nr, 1 + dc:1 + dc + nc]
        with np.errstate(invalid="ignore"):
            s = (zf - zn) / np.hypot(dr, dc)
        take = valid & (s > best)
        best = np.where(take, s, best)
        rcv = np.where(take, ip[1 + dr:1 + dr + nr, 1 + dc:1 + dc + nc], rcv)
    if open_boundary:
        rcv[beside_gap] = idx[beside_gap]
    return rcv.ravel()


def accumulate(receivers, weight=1.0):
    """
    Sum of ``weight`` over each cell and every cell upstream of it (drainage
    area with ``weight`` = cell area). Done one generation at a time (Kahn's
    algorithm, vectorized): a cell is added to its receiver once every cell
    draining to it has been. Raises if the receivers hold a cycle.
    """
    rcv = np.asarray(receivers, dtype=np.int64)
    n = rcv.size
    acc = np.broadcast_to(np.asarray(weight, dtype=float), (n,)).copy()
    moving = rcv != np.arange(n)
    indeg = np.bincount(rcv[moving], minlength=n)
    front = np.flatnonzero(indeg == 0)
    done = 0
    while front.size:
        done += front.size
        f = front[moving[front]]
        np.add.at(acc, rcv[f], acc[f])
        np.subtract.at(indeg, rcv[f], 1)
        r = np.unique(rcv[f])
        front = r[indeg[r] == 0]
    if done != n:
        raise ValueError("the receivers hold a cycle (%d cells never reached)" % (n - done))
    return acc


_RD_DCOL = np.array([0, -1, -1, 0, 1, 1, 1, 0, -1])     # richdem's neighbor order:
_RD_DROW = np.array([0, 0, -1, -1, -1, 0, 1, 1, 1])     # 1 W, 2 NW, 3 N, ... 8 SW


def richdem_receivers(zf):
    """
    D8 receivers from richdem's own flow directions
    (``richdem.flow_proportions(method='D8')``) on ``zf``. A cell richdem sends
    nowhere (the grid's edge, no data, an unfilled pit) is its own receiver.
    Returns flat DEM indices, int64.

    Measured on a noisy test surface (docs/analysis-dem-network/NOTES.md):
    richdem's D8 takes the largest elevation drop, not the largest drop per
    unit distance, so it agrees with :func:`d8_receivers` on about 73 % of
    cells and with a drop-only rule on about 95 %; accumulating these receivers
    reproduces ``richdem.FlowAccumulation(method='D8')`` exactly.
    """
    try:
        import richdem as rd
    except ImportError as err:
        raise ImportError("richdem_receivers needs richdem") from err
    zf = np.asarray(zf, dtype=float)
    nr, nc = zf.shape
    nodata = ~np.isfinite(zf)
    nd = -9999.0 if not np.any(zf == -9999.0) else float(np.nanmin(zf) - 1e6)
    r = rd.rdarray(np.where(nodata, nd, zf), no_data=nd)
    r.geotransform = (0.0, 1.0, 0.0, 0.0, 0.0, -1.0)
    flow_proportions = getattr(rd, "flow_proportions", None) or rd.FlowProportions
    props = np.asarray(flow_proportions(r, method="D8"))
    k = np.argmax(props, axis=2)
    none = props.max(axis=2) <= 0
    del props
    row, col = np.mgrid[0:nr, 0:nc]
    rcv = np.where(none | nodata, row * nc + col,
                   (row + _RD_DROW[k]) * nc + (col + _RD_DCOL[k]))
    return rcv.ravel().astype(np.int64)


def route(z, cell_size, fill="richdem", directions=None, open_boundary=True):
    """
    Fill, D8 receivers and drainage area [m2] in one call.

    ``fill``: ``"richdem"`` (Priority-Flood + epsilon) or ``"none"``.
    ``directions`` (no default: the caller chooses): ``"richdem"``
    (:func:`richdem_receivers`: richdem's D8, the largest drop) or ``"slope"``
    (:func:`d8_receivers`: steepest drop per unit distance, the rule of
    scripts/52 and of fastscapelib; ``open_boundary`` applies to it alone,
    richdem's edges are always outlets).

    Returns ``(zf, receivers, area)``: the routed surface, flat DEM-index
    receivers, and drainage area per cell (number of cells draining through it,
    itself included, times ``cell_size**2``; NaN on no data).
    """
    if directions not in ("richdem", "slope"):
        raise ValueError("directions must be 'richdem' or 'slope', not %r" % (directions,))
    zf = fill_depressions(z, method=fill)
    if directions == "richdem":
        rcv = richdem_receivers(zf)
    elif directions == "slope":
        rcv = d8_receivers(zf, open_boundary=open_boundary)
    else:
        raise ValueError("directions must be 'richdem' or 'slope', not %r" % (directions,))
    area = accumulate(rcv, weight=float(cell_size) ** 2)
    area[~np.isfinite(zf.ravel())] = np.nan
    return zf, rcv, area


def route_fastscapelib(z, cell_size):
    """
    The routing of MississippiBedrockTopography
    scripts/65_whitewater_profile_path.py:54-58, which built the Whitewater
    node tables: ``FlowGraph(grid, [PFloodSinkResolver(), SingleFlowRouter()])``
    with every border FIXED_VALUE, area = ``accumulate(ones)``. Returns
    ``(zf, receivers, area)`` as :func:`route`.
    """
    try:
        import fastscapelib as fs
    except ImportError as err:
        raise ImportError("route_fastscapelib needs fastscapelib") from err
    z = np.asarray(z, dtype=float)
    if not np.all(np.isfinite(z)):
        raise ValueError("route_fastscapelib takes no no-data cells")
    ny, nx = z.shape
    grid = fs.RasterGrid([ny, nx], [cell_size, cell_size], fs.NodeStatus.FIXED_VALUE)
    fg = fs.FlowGraph(grid, [fs.PFloodSinkResolver(), fs.SingleFlowRouter()])
    zf = np.array(fg.update_routes(z), dtype=float)
    rcv = np.asarray(fg.impl().receivers[:, 0]).astype(np.int64)
    area = np.asarray(fg.accumulate(np.ones((ny, nx))), dtype=float).ravel()
    return zf, rcv, area
