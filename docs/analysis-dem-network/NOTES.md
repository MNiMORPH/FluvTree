# Network from a DEM: notes

**IN PROGRESS**

Item 2 of FluvTree's BMI/Landlab preparation (AW): build a FluvTree network from a DEM in the
same map coordinates as a Landlab raster hillslope model. Worktree ~/models/FluvTree-dem,
branch feature/dem-network from feature/door3 at 30778f1.

## How the prior networks were built (read from the scripts, 2026-12-09)

MississippiBedrockTopography (read-only):

- `nodes_Middle.csv` is written by scripts/66_whitewater_profile_data.py, which adds geology
  columns to `path_Middle.csv` without changing s_m, x, y, z, z_filled, area_m2.
- `path_Middle.csv` is written by scripts/65_whitewater_profile_path.py: **fastscapelib**, not
  richdem. 5 m lidar ground (scratchpad lidar5/ground5m.tif) brought to 10 m by the minimum of
  each 2 x 2 block, over the basin bounding box (scripts/52's polygon), every border
  FIXED_VALUE; `FlowGraph(grid, [PFloodSinkResolver(), SingleFlowRouter()])` (priority flood,
  then D8 steepest descent); area = `accumulate(ones)` (cell count x cell area). Path from each
  fork's NHD source (snapped to the largest-area cell in the 3 x 3 window) along receivers to
  the cell nearest the NHD mouth point; s from the mouth, cell center to cell center;
  z = the unfilled 10 m minimum, z_filled = the priority-flood surface. The 10 m flow graph is
  saved as scratchpad route10.npz (rec, A, Z, Zf, x0, y0, cell, ny, nx), still on disk.
- scripts/52 (basin outline) and 40 (chi) used **richdem** FillDepressions(epsilon=True), then
  D8 receivers computed in numpy (steepest descent, diagonals by distance), richdem
  FlowAccumulation D8 as a check.
- Valley centerlines and widths for big rivers: skills valley-geometry-from-dem (least-cost
  path, sections every 1 km at 125 m on a 250 m grid) and river-valley-network.
- No GRASS or LSDTopoTools in the network scripts. GRASS appears only in scripts/36 and 37,
  to average the 1 m lidar to 5 m, not for routing.

## Wider search: every prior way a network was built (2026-12-09)

| Source (file:line) | Tool and method | Produced |
|---|---|---|
| MississippiBedrockTopography scripts/65_whitewater_profile_path.py:41-82 | fastscapelib 0.3.0 FlowGraph, PFloodSinkResolver + SingleFlowRouter (D8), FIXED_VALUE borders, 10 m min-of-5 m grid | path_{North,Middle,South}.csv; nodes_*.csv via scripts/66:138; route10.npz |
| same, scripts/52_whitewater_basin_outline.py:39-58 | richdem 2.2 FillDepressions(epsilon=True), numpy D8 receivers, richdem FlowAccumulation D8 as a check | whitewater_basin.geojson (basin only) |
| same, scripts/40_whitewater_chi_profile.py:17 | richdem fill + epsilon, D8, 30 m, mapped streams burned in 20 m | chi profile (no node table) |
| FluvTree scripts/drainageNetworkGRASS.py:35-50 (AW, 2025-12-06, from ToroChannelNetwork.py, AGU 2017) | GRASS r.watershed -s (D8), r.stream.extract threshold 3000, v.stream.network, v.stream.profiler | GRASS stream vector, GRLP segment lists |
| GRLP templates/network/whitewater_2m_net.py:200-215; preprocessing/network_preprocessing.py:1-15 | GRASS node-link JSON (grass-whitewater-sand.json, grass-whitewater-3DEP-sand.json), cleaned by GRLP preprocessing (despike, smooth, monotone envelope, coarsen) | GRLP Whitewater networks. Those JSONs are no longer in WhitewaterHapp/GIS (only a .gpkg is) |
| r.fluvial (~/dataanalysis/r.fluvial, AW) README, workflow.sh | r.watershed -s, r.stream.extract, v.stream.network json= (rivernetworkx node-link JSON with z, A, s per vertex), v.fluvial.profiler; r.fluvial.channelheads (slope_area / dreich / divides) for where channels begin; r.fluvial.fastscape for D8 routing | networks and long profiles; examples/clean_coarsen_network.py as GRLP's stage 2 |
| LandGraph scripts/stage_a_extract_network.sh (2026-09) | GRASS r.watershed -s routed unmasked, r.water.outlet, r.stream.extract 1 km2, v.stream.network; r.richdem.dephier for depressions | Trout Creek network (25 links, 13 heads); stages C on not built |
| GSFLOW-GRASS domain_builder/buildDomainGRASS.py:104-154 | r.watershed -s, r.stream.extract (drainage_threshold), v.stream.network, then v.gsflow_segments/reaches | GSFLOW segments and reaches |
| skill valley-geometry-from-dem (trace_valley.py:56, centerline_from_walls.py:83) | scipy dijkstra least-cost path, 250 m grid, cost (z - z_min + 1)^4 or wall distance; sections every 1 km | valley centerlines and widths (Minnesota, St. Croix, Savanna) |
| skill river-valley-network (build_segment.py, assemble_network.py) | 1 km nodes along those centerlines, joined at mapped junction km | the Upper Mississippi valley networks (FluvTree JSON) |
| MississippiTerraces paleoflow/ | the same skill scripts; no D8 routing found by grep | |
| LSDTT-Clubb-floodplain (~/projects) | LSDTopoTools 0.9 lsdtt-valley-metrics (floodplain masks), env `lsdtt` | Whitewater floodplain masks, not a network |

rivernetworkx representation (r.fluvial/rivernetworkx/core.py:53-167): DiGraph whose nodes are
segment cats and the outlet 0 (GRASS tostream convention); edge (cat, tostream) holds per-vertex
arrays x, y, z, A, s (upstream to downstream); the first vertex of each segment is moved onto
node `cat`, the last (the confluence, which is the next segment's first vertex) dropped, except
on the edge leaving the map. So FluvTree's segment `cat` = hstack(node[cat], edge arrays): the
same "confluence is the first node of the downstream segment" layout. A reader is small.

Installed here: GRASS 8 (/usr/bin/grass) with addons v.stream.network, v.stream.networkx,
r.fluvial.channelheads; rivernetworkx importable in base Python (from the r.fluvial checkout);
LSDTopoTools 0.9 in conda env `lsdtt` (lsdtt-channel-extraction, lsdtt-chi-mapping, ...);
richdem 2.2.0rc2 and rasterio 1.4.3 in base Python; landlab 2.10.1 in fluvtree-landlab.

Design record: FluvTree docs/DESIGN-structure-and-naming.md:125 says the DEM path is not
FluvTree's; LandGraph turns a DEM into a river-and-lake network and emits a GeoPackage that
`io/` reads. LandGraph (no remote) is stopped at stage B. AW (2026-12-09, via the coordinator):
"RichDEM is a good option ... So is LSD Topo Tools. So is GRASS." So this loader is a rivers-only
path, built on a tool-neutral converter (receivers or segment records to RiverNetwork); reading
LandGraph's GeoPackage stays the planned lake-bearing path.

Which prior network to reproduce: the Whitewater Middle Fork (nodes_Middle.csv), the only prior
D8 network with a node table and its DEM still on disk. Its method was fastscapelib, not
richdem; so two checks: (1) the converter on route10.npz's receivers (the original run's
routing) must reproduce the table exactly; (2) the richdem routing on the same 10 m grid against
the table, every difference traced to its cause.

## Log
