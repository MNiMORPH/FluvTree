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
- No GRASS or LSDTopoTools in these scripts (grep, below).

## Log
