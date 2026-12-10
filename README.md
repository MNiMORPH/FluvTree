# 🌳 FluvTree

***Directed convergent graph representation for river-network evolution***

FluvTree simulates the long-profile evolution of river networks. It stores each
network as a directed graph (the `RiverNetwork`), in which the edges are river
segments and the nodes are the junctions between them. Physical models are
*processes* that read fields from this graph and write them back to it, and
you may run several of them during each time step. The guiding principle is
that *FluvTree holds what is; its methods modify what is.*

FluvTree grew out of [GRLP](https://github.com/MNiMORPH/GRLP) (gravel-bed
rivers) and [SRLP](https://github.com/MNiMORPH/SRLP) (sand-bed rivers). It
places their long-profile physics on one shared network, alongside bedrock
incision, lakes, and backwater.

FluvTree is under active development (version 0.1.0). Please contact Andy
Wickert or open an [issue](https://github.com/MNiMORPH/FluvTree/issues) for
questions or assistance.

FluvTree currently includes the following:

* Transport-limited alluvial rivers may have gravel beds (`GravelBed`) or sand
  beds (`SandBed`).
* Rivers are confined by their valleys (by default). Each channel takes its
  self-formed width until this would exceed the valley width, `B`. A wider flow
  is bound by the valley walls, and its sediment discharge then follows a
  fixed-width transport law. To instead allow a self-formed channel everywhere
  (as in GRLP and SRLP), pass `valley_confined=False`.
* Bedrock rivers incise following the stream-power law (`StreamPower`). Where
  rock lies beneath alluvium (`rock_K` in the alluvial processes), FluvTree
  solves for the rock and alluvial surfaces together.
* Lakes may be held behind a sill (`RiverNetwork.add_lake`).
* Backwater (`backwater=True`) solves for the gradually varied water-surface
  profile together with the bed during each time step.
* The finite-volume solver is implicit, uses Newton iteration, and is second
  order in time (BDF2).
* River networks may be built from a DEM (`fluvtree.io.network_from_dem`). This
  requires the optional packages `richdem`, `rasterio`, and `rivernetworkx`.
* A CSDMS Basic Model Interface (`fluvtree.bmi.BmiFluvTree`) is configured with
  a YAML file, and can be used to build a Landlab `NetworkModelGrid`
  (`fluvtree.bmi.network_model_grid`). A Landlab component is not yet written.

## Sources to cite

When you use FluvTree, please cite the following two sources:

**Wickert, A. D., F. McNab, A. Hurst, N. Iscen, and J. Marggraf (2026), FluvTree: Simulating river-network geomorphic evolution using any combination of process rules, Abstract EP41B-08 presented at AGU26, American Geophysical Union, San Francisco, Calif., 10 Dec.**

The version of the code that you used, which is found in **CITATION.cff**,
automatically formatted by GitHub, and exposed in the web interface.

## Installation

FluvTree is not yet available on PyPI. To install the code from this
repository and/or to make changes to it locally and have this reflected
immediately in how FluvTree runs, use:

```sh
# Download the repository
git clone https://github.com/MNiMORPH/FluvTree.git

# Install it
# First, navigate to the root FluvTree directory. Then use:
cd FluvTree
pip install -e .

# You may need to --break-system-packages or create an environment for
# this to work.
```

FluvTree requires Python 3.9 or newer. `pip` will install its dependencies:
`numpy`, `scipy`, `networkx`, and `matplotlib`. The BMI additionally requires
`bmipy`, and the Landlab grid requires `landlab` (both optional). To run the
cross-validation tests against the published GRLP, add the `grlp` extra with
`pip install -e .[grlp]`.

## Learning how to use FluvTree

### Two tributaries and a base-level fall

In this example, two gravel-bed tributaries join to form a trunk stream. Base
level lies 10 m below the downstream end of the trunk stream when the run
begins.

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

This prints the incision along each segment. After 10,000 years, the wave of
incision has crossed the trunk stream and has just entered the larger
tributary:

```
0 [0.   0.   0.   0.   0.36]
1 [0. 0. 0. 0. 0.]
2 [3.93 5.02 6.19 7.42 8.7 ]
```

### Examples and documentation

Three short scripts in [examples/gravel_confined](examples/gravel_confined)
simulate a gravel-bed river that is confined by its valley. The README in that
folder includes their printed output.

YAML configuration files for the BMI are available in
[examples/bmi](examples/bmi).

Each test in the default tier of [tests](tests) checks one mechanism using a
small case.

Design notes are located in [docs](docs). Start with
`docs/fluvtree-engine-architecture.md` (state, processes, and solvers) and
`docs/DESIGN-general-width.md` (channel width, valley width, backwater, and
the finite-volume solver). `docs/GRLP-parity-and-gaps.md` lists which parts of
GRLP are and are not included in FluvTree.

Changes between versions are recorded in [CHANGELOG.md](CHANGELOG.md).

## Tests

The tests are divided into two tiers. Each test in the default tier checks one
mechanism using the smallest case that exercises it, and runs in a few seconds
at most. The long tier (`@pytest.mark.long`) contains full model runs. These
include multi-year simulations, comparisons with GRLP and SRLP, and
comparisons with stored reference solutions.

To run the tests, use:

```sh
pip install pytest

# The default tier, using 4 cores
python tests/run_tests.py -j 4
# Both tiers
python tests/run_tests.py --all
# List the named subsets of tests and the files in each
python tests/run_tests.py --list

# If you do not set -j, the tests will use 8 cores.
```

## License

FluvTree is licensed under the GNU General Public License, version 3 or later
(see [LICENSE](LICENSE)).
