"""
fluvtree.io: a network from a DEM, on a synthetic two-tributary valley (a Y).

The DEM is a V-shaped valley along a Y-shaped line (a trunk from the south edge,
two branches at 45 degrees, along D8 diagonals, so the unfilled surface has no
pits), tilted to the south, so the channels are
known: two heads, one confluence, one outlet. Each test reads what the loader
sets: the segment topology, the drainage area at the outlet against the basin
found independently (the cells whose receiver path ends there), the node order,
the raster cell of each node against its map position and its elevation, the
node spacing, the valley-floor mask, and a FluvTree step on the result. The
Middle Fork reproduction against a real table is
docs/analysis-dem-network/middle_fork_check.py.
"""

import numpy as np
import pytest

pytest.importorskip("rivernetworkx")

from fluvtree.io import RasterSpec, network_from_dem, valley_floor_mask   # noqa: E402
from fluvtree.io.routing import accumulate, d8_receivers, route          # noqa: E402

CELL = 10.0
THRESH = 50 * CELL * CELL          # channels from 50 cells of drainage area


def y_valley(nr=80, nc=61):
    """z, RasterSpec and outlet point of the Y valley."""
    spec = RasterSpec((nr, nc), 0.0, nr * CELL, CELL)
    col, row = np.meshgrid(np.arange(nc), np.arange(nr))
    x, y = (col + 0.5) * CELL, spec.north - (row + 0.5) * CELL
    xc, yj, L = nc * CELL / 2, 355.0, 280.0       # cell centers; branches at 45 degrees

    def dist(ax, ay, bx, by):
        t = np.clip(((x - ax) * (bx - ax) + (y - ay) * (by - ay))
                    / ((bx - ax) ** 2 + (by - ay) ** 2), 0, 1)
        return np.hypot(x - ax - t * (bx - ax), y - ay - t * (by - ay))

    d = np.minimum.reduce([dist(xc, 0, xc, yj),
                           dist(xc, yj, xc - L, yj + L),
                           dist(xc, yj, xc + L, yj + L)])
    return 100.0 + 0.01 * y + 0.2 * d, spec, (xc, 0.5 * CELL)


Z, SPEC, OUTLET = y_valley()
ROUTE = dict(fill="none", directions="slope")     # no pits: no richdem needed


def _net(**kw):
    return network_from_dem(Z, OUTLET, THRESH, spec=SPEC, **dict(ROUTE, z="filled", **kw))


def test_topology_two_heads_one_confluence():
    rn = _net()
    assert len(rn.segment_ids) == 3
    assert len(rn.head_segments()) == 2
    (mouth,) = rn.mouth_segments()
    assert sorted(rn.upstream_segments(mouth)) == sorted(rn.head_segments())


def test_every_channel_cell_is_one_node():
    """The channel cells of the basin (area at or above the threshold, draining to
    the outlet) are the network's nodes and base level, each exactly once."""
    zf, rcv, area = route(Z, CELL, **ROUTE)
    o = int(SPEC.dem_index_of(*OUTLET))
    r = rcv.copy()
    r[o] = o
    for _ in range(40):
        r = r[r]
    channel = np.flatnonzero((area >= THRESH) & (r == o))
    rn = _net()
    nodes = np.concatenate([rn.get_segment_field(s, "dem_index") for s in rn.segment_ids])
    nodes = np.r_[nodes, o]
    assert nodes.size == np.unique(nodes).size
    assert np.array_equal(np.sort(nodes), channel)


def test_outlet_area_is_the_basin_area():
    zf, rcv, area = route(Z, CELL, **ROUTE)
    o = int(SPEC.dem_index_of(*OUTLET))
    r = rcv.copy()                       # pointer jumping: where each path ends
    r[o] = o
    for _ in range(40):
        r = r[r]
    basin_cells = int(np.sum(r == o))
    rn = _net()
    A_out = rn.graph.nodes[rn.outlet_node()]["A"]
    assert A_out == basin_cells * CELL * CELL
    assert basin_cells > 0.5 * Z.size    # the valley, not a sliver


def test_nodes_run_upstream_to_downstream():
    rn = _net()
    x_bl = rn.graph.nodes[rn.outlet_node()]["x_bl"]
    for s in rn.segment_ids:
        x = rn.get_segment_field(s, "x")
        A = rn.get_segment_field(s, "A")
        assert np.all(np.diff(x) > 0)
        assert np.all(np.diff(A) >= 0)
        d = rn.downstream_segment(s)
        x_next = x_bl if d is None else rn.get_segment_field(d, "x")[0]
        assert x_next - x[-1] == pytest.approx(CELL, rel=0.5)   # one cell step on
    assert min(rn.get_segment_field(s, "x")[0] for s in rn.head_segments()) == 0.0


def test_raster_cell_matches_map_position_and_elevation():
    rn = _net()
    ll = SPEC.landlab_kwargs()
    nr, nc = ll["shape"]
    x0, y0 = ll["xy_of_lower_left"]
    z_landlab = np.flipud(Z).ravel()                 # a field on that Landlab grid
    for s in rn.segment_ids:
        rc = rn.get_segment_field(s, "raster_cell")
        assert np.array_equal(x0 + (rc % nc) * CELL, rn.get_segment_field(s, "map_x"))
        assert np.array_equal(y0 + (rc // nc) * CELL, rn.get_segment_field(s, "map_y"))
        assert np.array_equal(z_landlab[rc], rn.get_segment_field(s, "z"))


def test_raster_cell_addresses_a_landlab_grid():
    landlab = pytest.importorskip("landlab")
    rn = _net()
    grid = landlab.RasterModelGrid(**SPEC.landlab_kwargs())
    for s in rn.segment_ids:
        rc = rn.get_segment_field(s, "raster_cell")
        assert np.array_equal(grid.x_of_node[rc], rn.get_segment_field(s, "map_x"))
        assert np.array_equal(grid.y_of_node[rc], rn.get_segment_field(s, "map_y"))


def test_accumulate_against_a_loop():
    rcv = d8_receivers(Z)
    order = np.argsort(-Z.ravel(), kind="stable")    # Z has no flats on paths
    ref = np.ones(Z.size)
    for i in order:
        if rcv[i] != i:
            ref[rcv[i]] += ref[i]
    assert np.array_equal(accumulate(rcv), ref)


def test_dx_thins_nodes_and_keeps_minimum_lengths():
    full, thin = _net(), _net(dx=100.0)
    for s in thin.segment_ids:
        xf, xt = full.get_segment_field(s, "x"), thin.get_segment_field(s, "x")
        assert xt[0] == xf[0] and xt[-1] == xf[-1]
        assert np.all(np.diff(xt) > 0.4 * 100.0)
        assert np.all(np.diff(xt) < 2.0 * 100.0)
        assert len(xt) >= (3 if len(thin.upstream_segments(s)) > 1 else 2)


def test_valley_floor_mask_constant_width():
    B = 60.0
    rn = _net()
    m = valley_floor_mask(rn, SPEC, B=B)
    for s in rn.segment_ids:
        rc = rn.get_segment_field(s, "raster_cell")
        assert np.all(np.flipud(m).ravel()[rc])
    # distance of every masked cell center to the nearest node <= B/2 + a cell
    px = np.concatenate([rn.get_segment_field(s, "map_x") for s in rn.segment_ids])
    py = np.concatenate([rn.get_segment_field(s, "map_y") for s in rn.segment_ids])
    rows, cols = np.nonzero(m)
    cx, cy = SPEC.center_of(rows * SPEC.shape[1] + cols)
    d = np.min(np.hypot(cx[:, None] - px[None, :], cy[:, None] - py[None, :]), axis=1)
    assert d.max() <= B / 2 + CELL
    length = sum(np.ptp(rn.get_segment_field(s, "x")) + CELL for s in rn.segment_ids)
    assert m.sum() * CELL ** 2 == pytest.approx(length * B, rel=0.35)


def test_fluvtree_steps_on_the_loaded_network():
    from fluvtree.closures.sand import SandClosure
    from fluvtree.solvers.diffusion import DiffusionSolver
    C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    rn = _net(dx=50.0, Q=lambda A: 1e-6 * A, B=20.0, S0=0.01)
    z0 = np.concatenate([rn.get_segment_field(s, "z").copy() for s in rn.segment_ids])
    sv = DiffusionSolver(rn, C)
    sv.evolve(nt=1, dt=3.15e7)
    z1 = np.concatenate([rn.get_segment_field(s, "z") for s in rn.segment_ids])
    assert np.all(np.isfinite(z1))
    assert not np.array_equal(z0, z1)


def test_richdem_routing_gives_the_same_topology():
    pytest.importorskip("richdem")
    rn = network_from_dem(Z, OUTLET, THRESH, spec=SPEC,     # richdem fill and D8
                          directions="richdem", z="filled")
    assert len(rn.segment_ids) == 3 and len(rn.head_segments()) == 2


def test_flow_directions_have_no_default():
    """The D8 rule is the caller's choice (AW): routing without it raises."""
    with pytest.raises(ValueError, match="directions"):
        route(Z, CELL, fill="none")
    with pytest.raises(ValueError, match="directions"):
        network_from_dem(Z, OUTLET, THRESH, spec=SPEC, fill="none", z="filled")


def test_bed_elevation_source_has_no_default():
    """Filled or raw DEM for the bed is the caller's choice (AW)."""
    with pytest.raises(ValueError, match="z must be"):
        network_from_dem(Z, OUTLET, THRESH, spec=SPEC, fill="none", directions="slope")
