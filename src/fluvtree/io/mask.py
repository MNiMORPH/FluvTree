"""
The raster cells a FluvTree network owns: those within half a width of the
river's planform line.
"""

import numpy as np


def _polyline(rn, seg):
    """``(map_x, map_y, B)`` along a segment, joined to the first node of the
    segment below (or to base level at the outlet), so the line is unbroken
    across confluences."""
    px = np.asarray(rn.get_segment_field(seg, "map_x"), float)
    py = np.asarray(rn.get_segment_field(seg, "map_y"), float)
    b = np.asarray(rn.get_segment_field(seg, "B"), float) if "B" in rn.graph.edges[
        rn.edge_of(seg)] else np.full(px.size, np.nan)
    d = rn.downstream_segment(seg)
    if d is not None:
        nx_ = rn.get_segment_field(d, "map_x")[0]
        ny_ = rn.get_segment_field(d, "map_y")[0]
        px, py, b = np.r_[px, nx_], np.r_[py, ny_], np.r_[b, b[-1]]
    else:
        out = rn.graph.nodes[rn.outlet_node()]
        if "map_x" in out and "map_y" in out:
            px, py, b = np.r_[px, out["map_x"]], np.r_[py, out["map_y"]], np.r_[b, b[-1]]
    return px, py, b


def valley_floor_mask(rn, spec, B=None):
    """
    Boolean raster (``spec.shape``, DEM order: row 0 north) of the cells whose
    centers lie within ``B / 2`` of the network's planform line, the cells a
    FluvTree network owns when it is coupled to a raster model.

    The line runs through every node's ``map_x``, ``map_y`` and on to the
    next segment's first node and to base level. ``B``: a number [m], or None
    to use each segment's ``B`` field (interpolated along the line). A cell
    takes the width at its nearest line cell, and its distance is measured
    between cell centers (Euclidean distance transform from the cells the line
    crosses, the line sampled every quarter cell), so the edge of the mask is
    placed to within half a cell. The line's own cells are always in the mask.
    Needs scipy.
    """
    from scipy.ndimage import distance_transform_edt
    xs, ys, bs = [], [], []
    for seg in rn.segment_ids:
        px, py, b = _polyline(rn, seg)
        if B is not None:
            b = np.full(px.size, float(B))
        if np.any(~np.isfinite(b)):
            raise ValueError("segment %r has no width: give B, or set the field 'B'" % (seg,))
        step = np.hypot(np.diff(px), np.diff(py))
        s = np.r_[0.0, np.cumsum(step)]
        n = max(int(np.ceil(s[-1] / (0.25 * spec.cell))) + 1, 2)
        t = np.linspace(0.0, s[-1], n)
        xs.append(np.interp(t, s, px))
        ys.append(np.interp(t, s, py))
        bs.append(np.interp(t, s, b))
    xs, ys, bs = np.concatenate(xs), np.concatenate(ys), np.concatenate(bs)
    cell = spec.dem_index_of(xs, ys)
    ok = cell >= 0
    width = np.zeros(spec.shape[0] * spec.shape[1])
    np.maximum.at(width, cell[ok], bs[ok])         # widest of the points in a cell
    on_line = np.zeros(spec.shape, dtype=bool)
    on_line.flat[cell[ok]] = True
    dist, (ri, ci) = distance_transform_edt(~on_line, return_indices=True)
    near_width = width.reshape(spec.shape)[ri, ci]
    return dist * spec.cell <= 0.5 * near_width
