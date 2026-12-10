# 🌳 FluvTree

***Directed convergent graph representation for river-network evolution***

FluvTree evolves river long profiles through networks comprising edges (river segments) and nodes (tributary junctions).
It can flexibly incorporate a range of rules on how rivers evolve in response to drivers from the broader landscape.

When you use FluvTree, please cite:

**Wickert, A. D., F. McNab, A. Hurst, N. Iscen, and J. Marggraf (2026), FluvTree: Simulating river-network geomorphic evolution using any combination of process rules, Abstract EP41B-08 presented at AGU26, American Geophysical Union, San Francisco, Calif., 10 Dec.**

If you additionally want an up-to-date citation for the latest source-code release, please see that given in [CITATION.cff](CITATION.cff).

## Installation

You may install FluvTree from this repository:

```sh
git clone https://github.com/MNiMORPH/FluvTree.git
cd FluvTree
pip install -e .
```

### Dependencies

#### Required
* Python 3.9 or newer
* `numpy`
* `scipy`
* `networkx`
* `matplotlib`

#### Optional
* `bmipy` for the CSDMS Basic Model Interface
* `landlab`
* `richdem`
* `rasterio`
* `rivernetworkx`

#### Installing with apt

```sh
# Required
sudo apt install python3 python3-pip python3-numpy python3-scipy python3-networkx python3-matplotlib
# Optional
sudo apt install python3-rasterio
```

## Process modules

FluvTree currently incorporates a set of process modules:

| | **Process module** | **Notes** |
|:-:|---|---|
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/sand.png"><img src="media/icons/light/sand.png" width="64" alt=""></picture> | Sand-bed alluvial rivers | Equilibrium width ([SRLP](https://github.com/MNiMORPH/SRLP)) |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/gravel.png"><img src="media/icons/light/gravel.png" width="64" alt=""></picture> | Gravel-bed alluvial rivers | Equilibrium width ([GRLP](https://github.com/MNiMORPH/GRLP)) |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/stream_power.png"><img src="media/icons/light/stream_power.png" width="64" alt=""></picture> | Detachment-limited rivers | Implementing a stream-power rule |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/no_erosion.png"><img src="media/icons/light/no_erosion.png" width="64" alt=""></picture> | Static river bed | Unerodible |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/lake.png"><img src="media/icons/light/lake.png" width="64" alt=""></picture> | Lake basins | |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/backwater.png"><img src="media/icons/light/backwater.png" width="64" alt=""></picture> | Gradually varied hydraulics | I.e., backwater |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/channel_width.png"><img src="media/icons/light/channel_width.png" width="64" alt=""></picture> <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/floodplain.png"><img src="media/icons/light/floodplain.png" width="64" alt=""></picture> | Alluvial river channels with dynamically adjusting hydraulic geometry | In development |
| <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/abrasion.png"><img src="media/icons/light/abrasion.png" width="64" alt=""></picture> <picture><source media="(prefers-color-scheme: dark)" srcset="media/icons/dark/plucking.png"><img src="media/icons/light/plucking.png" width="64" alt=""></picture> | Mechanistic bedrock erosion | Planned |

## Integration

* DEM analysis to extract river networks and create inputs (`fluvtree.io.network_from_dem`; needs
  `richdem`, `rasterio`, and `rivernetworkx`).
* CSDMS Basic Model Interface (`fluvtree.bmi.BmiFluvTree`)
* Landlab `NetworkModelGrid` (`fluvtree.bmi.network_model_grid`)

## Example

*Gravel-bed rivers joining at a tributary junction*

```python
import numpy as np
import fluvtree as ft

# Two tributaries (segments 0 and 1) join to form a trunk (segment 2)
x = [np.arange(0, 50e3, 1e3), np.arange(0, 50e3, 1e3), np.arange(50e3, 100e3, 1e3)]
z = [1e-3 * (100e3 - xi) for xi in x]      # bed elevation [m]
Q = [50 * np.ones(50), 30 * np.ones(50), 80 * np.ones(50)]  # discharge [m^3/s]
B = [500 * np.ones(50)] * 3                # valley width [m]

net = ft.RiverNetwork.from_arrays([[], [], [0, 1]], [[2], [2], []], x, z, Q, B,
                                  S0=1e-3, x_bl=100e3, z_bl=-10.)  # base level drops 10 m
model = ft.FluvTree(net)
model.add(ft.GravelBed(D=0.03))            # 3-cm gravel
model.run(dt=3.15e10, nt=10)               # ten steps of 1000 years

for s in net.segment_ids:                  # incision every 10 km [m]
    print(s, (z[s] - net.get_segment_field(s, "z"))[::10].round(2))
```

