"""
The decisive check of fluvtree.io: reproduce the Whitewater Middle Fork node table
(MississippiBedrockTopography new_data/whitewater/profile/nodes_Middle.csv, written by
scripts/65_whitewater_profile_path.py and 66) with the DEM loader.

Inputs (read-only):
  route10.npz  the original 10 m flow graph of scripts/65 (fastscapelib PFloodSinkResolver +
               SingleFlowRouter on the 10 m minimum of the 5 m lidar, FIXED_VALUE borders):
               rec (receivers), Z (the 10 m grid, unfilled), Zf (filled, float32), x0, y0, cell
  nodes_Middle.csv  the reference: s_m, x, y, z (= Z), z_filled (= Zf), area_m2 (%.2f)

Three runs, each a FluvTree network with area_threshold = the Middle Fork head cell's own area
(3600 m2, so the whole path is channel), outlet = the table's last row (the cell scripts/65 chose
nearest the NHD mouth point), dx None (every cell):
  A  same way: the original fastscapelib receivers through stream_records -> rivernetworkx ->
     from_rivernetworkx; area from fluvtree.io.routing.accumulate on those receivers.
     Expected: the table, node for node.
  B  richdem, the loader's default: Priority-Flood + epsilon, richdem's D8.
  C  richdem fill, slope-based D8 (fastscapelib's rule), to separate the fill from the
     direction rule.
For B and C the head is the table's first cell; the outlet is the cell of the routed path from
that head nearest the table's outlet (outlet_on_path, scripts/65's rule).

Run: PYTHONPATH=src ~/anaconda3/bin/python docs/analysis-dem-network/middle_fork_check.py
"""
import sys
import time

import numpy as np
import pandas as pd
import rivernetworkx as rnx

from fluvtree.io import RasterSpec, from_rivernetworkx, outlet_on_path, stream_records
from fluvtree.io.routing import accumulate, route

SP = ('/tmp/claude-1000/-home-awickert-Dropbox-Papers-InProgress-MississippiTerraces/'
      'c6a8cad0-4cd3-4474-81d5-92b48f5f6ca0/scratchpad/')
TABLE = ('/home/awickert/projects/MississippiBedrockTopography/new_data/whitewater/'
         'profile/nodes_Middle.csv')
R = np.load(SP + 'route10.npz')
ny, nx, cell = int(R['ny']), int(R['nx']), float(R['cell'])
spec = RasterSpec((ny, nx), float(R['x0']), float(R['y0']), cell)
Z = R['Z'].astype(float)
T = pd.read_csv(TABLE)
print('inputs: route10.npz (rec, Z, Zf; %d x %d cells at %g m), %s (%d rows)'
      % (ny, nx, cell, TABLE, len(T)))
outlet = (T.x.iloc[-1], T.y.iloc[-1])
head_cell = int(spec.dem_index_of(T.x.iloc[0], T.y.iloc[0]))
THRESH = float(T.area_m2.iloc[0])
print('outlet (table last row) %.1f E %.1f N; head cell (table first row) %d; '
      'area_threshold %.0f m2 (the head cell area in the table)' % (outlet + (head_cell, THRESH)))


def path_table(rn):
    """The FluvTree nodes from the segment holding the head cell to base level, as a table
    ordered head to outlet (base level appended)."""
    seg = [s for s in rn.segment_ids
           if head_cell in set(rn.get_segment_field(s, 'dem_index').tolist())]
    if not seg:
        return None
    rows = []
    for k, s in enumerate(rn.walk_downstream(seg[0])):
        f = {n: np.asarray(rn.get_segment_field(s, n)) for n in
             ('s', 'map_x', 'map_y', 'z_dem', 'z_filled', 'A', 'dem_index', 'raster_cell')}
        i0 = 0
        if k == 0:
            i0 = int(np.flatnonzero(f['dem_index'] == head_cell)[0])
        rows.append(pd.DataFrame({n: v[i0:] for n, v in f.items()}))
    o = rn.graph.nodes[rn.outlet_node()]
    rows.append(pd.DataFrame({'s': [0.0], 'map_x': [o['map_x']], 'map_y': [o['map_y']],
                              'z_dem': [np.nan], 'z_filled': [o['z_bl']], 'A': [o['A']],
                              'dem_index': [spec.dem_index_of(o['map_x'], o['map_y'])],
                              'raster_cell': [o['raster_cell']]}))
    return pd.concat(rows, ignore_index=True)


def build(rcv, area, zf, label, outlet=outlet):
    t = time.time()
    rec = stream_records(rcv, area, spec, outlet, THRESH, z=zf, z_filled=zf, z_dem=Z)
    G = rnx.build_graph(rec)
    rn = from_rivernetworkx(G, spec=spec)
    print('%s: %d segments, %d heads, %d nodes, %.1f s' % (
        label, len(rn.segment_ids), len(rn.head_segments()),
        sum(len(rn.get_segment_field(s, 'x')) for s in rn.segment_ids), time.time() - t))
    return rn


def compare(P, label):
    if P is None:
        print('%s: the head cell is not on the network' % label)
        return
    print('%s: path %d nodes, s at the head %.2f m; table %d rows, s at the head %.2f m'
          % (label, len(P), P.s.iloc[0], len(T), T.s_m.iloc[0]))
    if len(P) == len(T) and np.array_equal(P.map_x.values, T.x.values) \
            and np.array_equal(P.map_y.values, T.y.values):
        print('  same cells in the same order: yes')
        for a, b in (('s', 's_m'), ('z_filled', 'z_filled'), ('A', 'area_m2')):
            d = np.round(P[a].values, 2) - T[b].values
            print('  %-8s max |loader rounded to 0.01 - table| = %.3g (%s)' % (
                a, np.nanmax(np.abs(d)), b))
        d = np.round(P.z_dem.values[:-1], 2) - T.z.values[:-1]
        print('  z_dem    max |loader rounded to 0.01 - table z| = %.3g (base level row has no z_dem)'
              % np.nanmax(np.abs(d)))
        return
    # different paths: distance from each table node to the nearest path node, and the
    # quantities at that nearest node
    from scipy.spatial import cKDTree
    d, j = cKDTree(np.c_[P.map_x, P.map_y]).query(np.c_[T.x, T.y])
    same = np.isin(spec.dem_index_of(T.x, T.y), P.dem_index.values.astype(np.int64))
    print('  table cells also on the loader path: %d of %d (%.3f)' % (same.sum(), len(T), same.mean()))
    print('  planform distance, table node to nearest loader node: median %.1f m, p95 %.1f m, max %.1f m'
          % (np.median(d), np.percentile(d, 95), d.max()))
    rA = P.A.values[j] / T.area_m2.values - 1
    print('  drainage area, loader/table - 1 at the nearest node: median %.2e, p5 %.2e, p95 %.2e; '
          'at the outlet %.2e' % (np.median(rA), np.percentile(rA, 5), np.percentile(rA, 95), rA[-1]))
    print('  length (s at the head) loader - table: %.1f m (%.4f)' % (
        P.s.iloc[0] - T.s_m.iloc[0], P.s.iloc[0] / T.s_m.iloc[0] - 1))
    dz = P.z_dem.values[j] - T.z.values
    print('  z_dem at the nearest node - table z: median %.3f m, p5 %.3f, p95 %.3f'
          % (np.nanmedian(dz), np.nanpercentile(dz, 5), np.nanpercentile(dz, 95)))
    dzf = P.z_filled.values[j] - T.z_filled.values
    print('  z_filled at the nearest node - table z_filled: median %.3f m, p5 %.3f, p95 %.3f'
          % (np.nanmedian(dzf), np.nanpercentile(dzf, 5), np.nanpercentile(dzf, 95)))
    return d, same


which = sys.argv[1:] or ['A', 'B', 'C']
if 'A' in which:
    rcv = R['rec'].astype(np.int64)
    t = time.time()
    area = accumulate(rcv, weight=cell * cell)
    dA = np.abs(area - R['A'].ravel().astype(float))
    print('A: accumulate on the fastscapelib receivers, %.1f s; against route10 A (float32): '
          'max |diff| %.3g m2, max relative %.3g' % (time.time() - t, dA.max(),
                                                      np.max(dA / np.maximum(area, 1))))
    rn = build(rcv, area, R['Zf'].astype(float), 'A (fastscapelib receivers)')
    P = path_table(rn)
    compare(P, 'A')
    rc = P.raster_cell.values.astype(np.int64)
    lx = spec.west + 0.5 * cell + (rc % nx) * cell
    ly = (spec.north - ny * cell + 0.5 * cell) + (rc // nx) * cell
    print('  raster_cell -> Landlab node x, y against map_x, map_y: max |diff| %.3g m'
          % max(np.abs(lx - P.map_x).max(), np.abs(ly - P.map_y).max()))
    del rn, rcv, area
for lab, directions in (('B', 'richdem'), ('C', 'slope')):
    if lab not in which:
        continue
    t = time.time()
    zf, rcv, area = route(Z, cell, fill='richdem', directions=directions)
    print('%s: richdem fill + %s D8 routing, %.1f s' % (lab, directions, time.time() - t))
    dzf = zf.ravel() - R['Zf'].ravel().astype(float)
    print('  richdem filled surface - fastscapelib filled (float32): cells raised differently '
          '(|diff| > 0.01 m) %d; max |diff| %.3g m' % ((np.abs(dzf) > 0.01).sum(), np.abs(dzf).max()))
    agree = rcv == R['rec'].astype(np.int64)
    print('  receivers equal to fastscapelib\'s: %.4f of cells' % agree.mean())
    out = outlet_on_path(rcv, spec, (T.x.iloc[0], T.y.iloc[0]), outlet)
    print('  outlet: the cell of the routed path from the head nearest the table outlet '
          '(scripts/65 rule): %.1f E %.1f N, %.1f m from it' % (out + (np.hypot(out[0] - outlet[0], out[1] - outlet[1]),)))
    rn = build(rcv, area, zf, lab, outlet=out)
    compare(path_table(rn), lab)
    del rn, zf, rcv, area
