# 🌳 FluvTree

***Directed convergent graph representation for river-network evolution***

FluvTree evolves river long profiles through networks comprising edges (river segments) and nodes (tributary junctions).
It can flexibly incorporate a range of rules on how rivers evolve in response to drivers from the broader landscape.

When you use FluvTree, please cite:

**Wickert, A. D., F. McNab, A. Hurst, N. Iscen, and J. Marggraf (2026), FluvTree: Simulating river-network geomorphic evolution using any combination of process rules, Abstract EP41B-08 presented at AGU26, American Geophysical Union, San Francisco, Calif., 10 Dec.**

If you additionally want an up-to-date citation for the latest source-code release, please see that given in [CITATION.cff](CITATION.cff).

## Installation

FluvTree requires Python 3.9 or newer.

```sh
# Dependencies, using apt
# Required
sudo apt install python3 python3-pip python3-numpy python3-scipy python3-networkx python3-matplotlib
# Optional (the others are available only through pip)
sudo apt install python3-rasterio

# Dependencies, using pip
# Required
pip install numpy scipy networkx matplotlib
# Optional
pip install bmipy landlab richdem rasterio
pip install git+https://github.com/awickert/r.fluvial.git  # rivernetworkx

# FluvTree
git clone https://github.com/MNiMORPH/FluvTree.git
cd FluvTree
pip install -e .
```

## Process modules

FluvTree currently incorporates a set of process modules:

| | **Process module** | **Notes** |
|:-:|---|---|
| <img src="media/icons/light/sand.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/sand.png#gh-dark-mode-only" width="64" alt=""> | Sand-bed alluvial rivers | Equilibrium width ([SRLP](https://github.com/MNiMORPH/SRLP)) |
| <img src="media/icons/light/gravel.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/gravel.png#gh-dark-mode-only" width="64" alt=""> | Gravel-bed alluvial rivers | Equilibrium width ([GRLP](https://github.com/MNiMORPH/GRLP)) |
| <img src="media/icons/light/stream_power.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/stream_power.png#gh-dark-mode-only" width="64" alt=""> | Detachment-limited rivers | Implementing a stream-power rule |
| <img src="media/icons/light/no_erosion.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/no_erosion.png#gh-dark-mode-only" width="64" alt=""> | Static river bed | Unerodible |
| <img src="media/icons/light/lake.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/lake.png#gh-dark-mode-only" width="64" alt=""> | Lake basins | |
| <img src="media/icons/light/backwater.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/backwater.png#gh-dark-mode-only" width="64" alt=""> | Gradually varied hydraulics | I.e., backwater |
| <img src="media/icons/light/channel_width.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/channel_width.png#gh-dark-mode-only" width="64" alt=""> <img src="media/icons/light/floodplain.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/floodplain.png#gh-dark-mode-only" width="64" alt=""> | Alluvial river channels with dynamically adjusting hydraulic geometry | In development |
| <img src="media/icons/light/abrasion.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/abrasion.png#gh-dark-mode-only" width="64" alt=""> <img src="media/icons/light/plucking.png#gh-light-mode-only" width="64" alt=""><img src="media/icons/dark/plucking.png#gh-dark-mode-only" width="64" alt=""> | Mechanistic bedrock erosion | Planned |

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

