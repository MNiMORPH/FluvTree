# 🌳 FluvTree

***Directed convergent graph representation for river-network evolution***

FluvTree evolves river long profiles on networks. The state of a river network
is one directed graph, the `RiverNetwork` – edges are segments (reaches), nodes
are junctions – and physical models are *processes* that read named fields off
the graph and write them back. *FluvTree holds what is; its methods modify what
is.*

FluvTree grows out of [GRLP](https://github.com/MNiMORPH/GRLP) (gravel-bed
rivers) and [SRLP](https://github.com/MNiMORPH/SRLP) (sand-bed rivers). It
carries their long-profile physics onto one shared network, on which several
processes run each time step.

FluvTree is under active development (version 0.1.0). Please contact Andy
Wickert or open an [issue](https://github.com/MNiMORPH/FluvTree/issues) for
questions or assistance.

## What FluvTree does

* `GravelBed` and `SandBed`: transport-limited alluvial rivers with gravel- and
  sand-bed closures.
* A river is confined by its valley by default. The channel takes its
  self-formed width until that would exceed the valley width `B`; there the
  flow becomes wall-bound, and the sediment discharge follows a fixed-width
  transport law. To obtain the behavior of GRLP and SRLP instead – a
  self-formed channel everywhere – pass `valley_confined=False`.
* `StreamPower`: bedrock incision by stream power. Rock under alluvium
  (`rock_K` on the alluvial processes) is solved together with the alluvial
  surface.
* Lakes held behind a sill (`RiverNetwork.add_lake`).
* Backwater (`backwater=True`): the gradually varied water-surface profile,
  solved together with the bed in every time step.
* The finite-volume solver is implicit: Newton iteration, second order in time
  (BDF2).
* Networks from a DEM (`fluvtree.io.network_from_dem`; needs the optional
  `richdem`, `rasterio`, and `rivernetworkx`).
* A CSDMS Basic Model Interface (`fluvtree.bmi.BmiFluvTree`, configured by a
  YAML file), and a Landlab `NetworkModelGrid` built from it
  (`fluvtree.bmi.network_model_grid`). A Landlab component is not yet written.

## Installation

FluvTree is not yet on PyPI. To install it from this repository:

```sh
git clone https://github.com/MNiMORPH/FluvTree.git
cd FluvTree
pip install -e .
```

FluvTree needs Python 3.9 or newer, and `numpy`, `scipy`, `networkx`, and
`matplotlib`, which `pip` installs. The BMI needs `bmipy`, and the Landlab grid
needs `landlab` (both optional). The optional `grlp` extra
(`pip install -e .[grlp]`) adds the published GRLP for the cross-validation
tests.

## A first run

Two gravel-bed tributaries join to form a trunk stream, and base level drops
10 m:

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

This prints the incision on each segment. After 10,000 years, the wave of
incision has crossed the trunk and just reached the lower end of the larger
tributary:

```
0 [0.   0.   0.   0.   0.36]
1 [0. 0. 0. 0. 0.]
2 [3.93 5.02 6.19 7.42 8.7 ]
```

## Learning how to use FluvTree

* [examples/gravel_confined](examples/gravel_confined): three short scripts on
  a gravel-bed river confined by its valley, each with its printed output in
  the README there.
* [examples/bmi](examples/bmi): YAML configuration files for the BMI.
* [tests](tests): each test of the default tier checks one mechanism on a
  small case.
* [docs](docs): design notes. Start with
  `docs/fluvtree-engine-architecture.md` (state, processes, and solvers) and
  `docs/DESIGN-general-width.md` (channel width, valley width, backwater, and
  the finite-volume solver). `docs/GRLP-parity-and-gaps.md` lists what of GRLP
  is and is not in FluvTree.
* [CHANGELOG.md](CHANGELOG.md)

## Tests

The tests come in two tiers. The default tier is unit-like: each test checks
one mechanism on the smallest case that exercises it, in a few seconds at
most. The long tier (`@pytest.mark.long`) holds the whole runs: multi-year
evolves, comparisons with the base models, and stored references followed to
their end.

```sh
pip install pytest
python tests/run_tests.py -j 4            # the default tier, on 4 workers
python tests/run_tests.py --all           # both tiers
python tests/run_tests.py --list          # the named subsets and their files
```

`-j` (default 8) is the number of cores a run takes.

## Sources to cite

When you use FluvTree, please cite the version of the code that you used,
which is found in **CITATION.cff**, automatically formatted by GitHub, and
exposed in the web interface.

FluvTree's gravel-bed physics and its fixed-width transport law come from GRLP.
If you use them, please also cite:

**Wickert, A. D. and T. F. Schildgen (2019), [Long-Profile Evolution of Transport-Limited Gravel-Bed Rivers](https://www.earth-surf-dynam.net/7/17/2019/esurf-7-17-2019.html), *Earth Surf. Dynam.*, *7*, 17–43, doi:10.5194/esurf-7-17-2019.**

## License

GPL-3.0-or-later; see [LICENSE](LICENSE).
