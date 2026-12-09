"""FluvTree through its BMI, handing its river to Landlab (one way).

1. BmiFluvTree on examples/bmi/sand_Y.yaml (a sand Y network with planform coordinates); five one-year steps.
2. network_model_grid: a Landlab NetworkModelGrid of the same nodes and links; the bed goes at_node, the channel
   width at_link, through the returned index maps (Landlab numbers nodes and links its own way).
3. A tiny RasterModelGrid (7 x 9, 1 km) over the same map: the raster node nearest each river node is a FIXED_VALUE
   boundary at the river's bed, and LinearDiffuser (D = 10 m2/yr, PROVISIONAL, mine) relaxes an initial 10 m
   upland towards it, the river setting base level for the hillslopes. Nothing goes back to FluvTree.
Run from the worktree root, in the env with landlab:
  PYTHONPATH=src /home/awickert/anaconda3/envs/fluvtree-landlab/bin/python docs/analysis-bmi/landlab_demo.py
"""
import os

import numpy as np
from landlab import RasterModelGrid
from landlab.components import LinearDiffuser

from fluvtree.bmi import BmiFluvTree, network_model_grid

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
YR = 365.25 * 86400.0

bmi = BmiFluvTree()
bmi.initialize(os.path.join(ROOT, 'examples', 'bmi', 'sand_Y.yaml'))
n, ne = bmi.get_grid_node_count(0), bmi.get_grid_edge_count(0)
z0 = bmi.get_value('channel_bottom__elevation', np.empty(n))
for _ in range(5):
    bmi.update()
z = bmi.get_value('channel_bottom__elevation', np.empty(n))
b = bmi.get_value('channel_x-section_top__width', np.empty(ne))
print(f'FluvTree via BMI: {n} nodes, {ne} edges; t = {bmi.get_current_time() / YR:g} yr; '
      f'bed change min {np.min(z - z0):.4f} m, max {np.max(z - z0):.4f} m')

mg, node, link = network_model_grid(bmi)
mg.add_field('channel_bottom__elevation', np.empty(n), at='node', units='m')
mg.at_node['channel_bottom__elevation'][node] = z
mg.add_field('channel_x-section_top__width', np.full(mg.number_of_links, np.nan), at='link', units='m')
mg.at_link['channel_x-section_top__width'][link] = b
back = mg.at_node['channel_bottom__elevation'][node]
print(f'NetworkModelGrid: {mg.number_of_nodes} nodes, {mg.number_of_links} links; '
      f'bed read back in BMI order equals the BMI bed: {np.array_equal(back, z)}; '
      f'outlet status {mg.status_at_node[node[-1]]} (FIXED_VALUE = {mg.BC_NODE_IS_FIXED_VALUE})')
print('channel_node_spacing (FluvTree) vs length_of_link (chord) on BMI edges 0 and 8 [m]:',
      mg.at_link['channel_node_spacing'][link[[0, 8]]], mg.length_of_link[link[[0, 8]]])
print('channel_cell_length at_node, BMI order [m]:', mg.at_node['channel_cell_length'][node])

rg = RasterModelGrid((7, 9), xy_spacing=1000.0, xy_of_lower_left=(0.0, -3000.0))
topo = rg.add_full('topographic__elevation', 10.0, at='node')
x = bmi.get_grid_x(0, np.empty(n))
y = bmi.get_grid_y(0, np.empty(n))
nearest = np.array([rg.find_nearest_node((xi, yi)) for xi, yi in zip(x, y)])
river = {}
for i, r in enumerate(nearest):       # one raster node may hold several river nodes: the lowest bed
    river[r] = min(river.get(r, np.inf), z[i])
cells = np.array(sorted(river))
topo[cells] = [river[r] for r in cells]
rg.status_at_node[cells] = rg.BC_NODE_IS_FIXED_VALUE
dif = LinearDiffuser(rg, linear_diffusivity=10.0 / YR)
for _ in range(100):
    dif.run_one_step(1000.0 * YR)
core = rg.core_nodes
print(f'RasterModelGrid: {len(cells)} river nodes fixed at the FluvTree bed; after 1e5 yr of LinearDiffuser '
      f'the core nodes range {topo[core].min():.3f} to {topo[core].max():.3f} m (from 10 m)')
bmi.finalize()
