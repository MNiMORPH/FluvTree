# FluvTree
Directed convergent graph representation for river-network evolution

FluvTree evolves river long profiles on networks. The state of a river network
is one directed graph, the `RiverNetwork` – edges are segments (reaches), nodes
are junctions – and physical models are *processes* that read named fields off
the graph and write them back. *FluvTree holds what is; its methods modify what
is.*

**A river is confined by its valley by default.** The channel takes its
self-formed width until that would exceed the valley width `B`; there the flow
becomes wall-bound, and the sediment discharge follows a fixed-width transport
law. To obtain the behavior of GRLP and SRLP instead – a self-formed channel
everywhere, even where it is wider than its valley – pass
`valley_confined=False` (see [Channel width and valley width](#channel-width-and-valley-width)).

## Install

```sh
pip install -e .
```

FluvTree needs `numpy`, `scipy`, `networkx`, and `matplotlib`. The optional
`grlp` extra (`pip install -e .[grlp]`) adds the published GRLP for the
cross-validation tests; the built-in solvers do not need it.

## A first run

A single sand-bed reach in a valley that is narrower than the channel that the
river would form on its own:

```python
import numpy as np
import fluvtree as ft

# One reach: 60 nodes, 2 km apart, in a 1,500-m-wide valley
x = 2000.0 * np.arange(60)
x_bl = x[-1] + 2000.0                      # base level, one cell past the last node
z = 1.5e-4 * (x_bl - x)                    # initial bed elevation [m]
Q = 12000.0 * np.ones(x.size)              # water discharge [m^3/s]
B = 1500.0 * np.ones(x.size)               # valley width [m]

net = ft.RiverNetwork.from_arrays(
    [[]], [[]],                            # one segment: nothing upstream or downstream
    [x], [z], [Q], [B],
    S0=1.5e-4, x_bl=x_bl, z_bl=0.0)

model = ft.FluvTree(net)
model.add(ft.SandBed(D=0.5e-3, n=0.035, tau_crit_bank=6.0))
model.run(dt=3e9, nt=3)                    # three steps of 3e9 s

b = net.get_segment_field(0, "b")                    # channel width [m]
wall_bound = net.get_segment_field(0, "wall_bound")  # True where b has reached B
```

The self-formed width at this discharge and slope is about 2,430 m, so the
channel fills its 1,500-m valley: `b` is 1,500 m and `wall_bound` is `True` at
every node.

The processes that a model can hold are `GravelBed`, `SandBed`, `StreamPower`,
`FixedBed`, and `Rule`, plus `GRLP`, an adapter to the published `grlp` for
cross-validation. `GravelBed` and `SandBed` are the same process with a
different transport closure. "Gravel" and "sand" are conventional shorthand:
the discriminators are the banks (noncohesive, at a grain threshold, against
cohesive mud) and form drag.

A gravel-bed river that is confined by its valley needs a grain size, because
its self-formed width depends on it:

```python
ft.GravelBed(D=0.05)                   # confined by the valley (the default)
ft.GravelBed(valley_confined=False)    # GRLP behavior; D is optional; warns
ft.GravelBed()                         # ValueError: supply D, or set valley_confined=False
```

## Channel width and valley width

FluvTree keeps two widths apart.

- The **valley width** `B` is an input field on the network. It sets the
  sediment storage in the Exner balance, and it confines the channel.
- The **channel width** `b` is a result. `GravelBed`, `SandBed`, and
  `DiffusionProcess` write it to the network each time they advance the bed
  with `valley_confined=True`, together with the flag `wall_bound`.

General code (`fluvtree.width`) selects the channel width in one place, in
this order: (1) an imposed channel width, where one is given; (2) otherwise
the width that the closure proposes, limited to the valley width; (3) otherwise
– for a closure with no self-forming theory – the valley width. The closures
keep all of the physics and answer two questions: what is the rate at a given
discharge, slope, and channel width, and what width would the river form on its
own? A closure never reads `B` and never limits a width.

**`valley_confined`** (default `True`). `GravelBed`, `SandBed`, and
`DiffusionProcess` take this switch. With `valley_confined=False` the river
takes its self-formed hydraulic geometry everywhere, as in GRLP and SRLP, and
the process issues an `UnconfinedValleyWarning`
(`fluvtree.processes`) when it is set up:

> valley_confined=False: all long-profile evolution will be calculated using a
> self-formed river hydraulic geometry, even where it exceeds the valley width.
> No check will be made.

The unconfined processes write no `b` and compare nothing with `B`. Two
options are unconfined-only: `niter` (a fixed number of Picard iterations) and
`gravel_attrition` (Sternberg downstream fining, whose sink is written for the
flux of the self-formed channel).

**`b_engineered`**. This optional segment field imposes a channel width from
outside – an engineered or otherwise known channel, narrower than or equal to
its valley. Give `nan` wherever no width is imposed. An imposed width that
exceeds the valley width raises an error.

```python
net.set_segment_field(0, "b_engineered", 800.0 * np.ones(x.size))
```

**Fixed-width transport.** Where the width is given and not self-formed, the
closures use fixed-width laws that equal the self-formed flux at the
self-formed width, so that a channel meets its valley walls with no step in
sediment discharge:

- gravel: Wickert and Schildgen (2019), Sect. 2.2, with the coefficient
  `0.17**(3/5)`; no transport at or below the threshold of motion;
- sand: Engelund–Hansen on the Manning depth,
  `Q_s = k_w Q**1.7 b**-0.7 S**1.65`.

**Hydraulic radius.** For a river confined by its valley, `GravelBed` and
`SandBed` use the hydraulic radius of a rectangular channel in place of the flow
depth in the flow resistance and the bed stress (`hydraulic_radius=True`, the
default when confined under normal flow). A self-formed channel then carries the
wide-channel load times `f = R_h / h`, slightly below 1 for a wide river, and no
self-formed channel exists below a discharge floor, where it would be narrower
than twice its depth. `valley_confined=False` keeps the depth, as GRLP and SRLP
do. With `backwater` the hydraulic radius is not yet available
(`docs/ENHANCEMENT-hydraulic-radius.md`).

**No water, no sediment.** In the `FiniteVolumeSolver`, a branch with `Q = 0`
carries no sediment. Where such a branch joins one that carries water, both
solvers warn: the bed of the dry branch cannot follow the junction and may be
left hanging above it.

## Two long-profile solvers

Both solvers evolve bed elevation from the same sediment balance on the same
network, and both share the base class `LongProfileSolver` (network access,
valley-storage geometry, and the BDF2 time-stepping history).

- **`DiffusionSolver`** is the finite-difference solution of the Exner equation
  with the power law `Q_s = k_Qs I Q S**p` substituted and expanded. It
  reproduces GRLP and SRLP, and it serves `valley_confined=False`.
- **`FiniteVolumeSolver`** is the Exner balance in conservative (flux) form.
  Each node is a cell; each face between cells carries one sediment flux from
  the closure; a cell changes by what crosses its faces. A damped Newton
  iteration drives the sediment imbalance of every cell to a tolerance
  (default `1e-6` m, expressed as the bed-elevation change that the imbalance
  would cause). The assembly is vectorized. This solver serves
  `valley_confined=True`, and it writes `b` and `wall_bound`.

On a self-formed sand river the two agree to 8.2e-13 m away from the channel
head, and differ by up to 0.090 m in the first 20 of 1,600 nodes while the
profile adjusts, because they apply the head supply differently; their steady
states are the same (measured 2026-11-26; `docs/DESIGN-general-width.md`,
Sect. 8).

## Backwater

By default the flow is normal flow: the friction slope that drives the water and
the sediment equals the bed slope. That fails within a backwater length (about
depth over slope) of a control such as base level, a lake, or a sill. With
`backwater=True` the confined processes compute the gradually varied
water-surface profile by the standard step method and solve it together with the
bed in every time step, so the bed and the water surface stay consistent:

```python
model.add(ft.SandBed(D=0.5e-3, n=0.035, tau_crit_bank=6.0,
                     backwater=True, water_level=20.0))
```

- With `floodplain=True` the flow runs in a channel of given width and bank
  height with a flat floodplain beside it (the divided-channel method). The
  bed elevation `z` is then the valley floor, and the water flows over the
  thalweg, one bank height below. Water above the bank tops is overbank flow;
  only the channel's share of the discharge moves bed material, so standing
  water over the floodplain holds it. The channel is that of the initial bed
  and is held fixed. Fields: `thalweg`, `bank_height`, `overbank`,
  `Q_channel` (`docs/DESIGN-thalweg-and-floodplain.md`).
- `water_level` is the water-surface elevation at base level; the bed elevation
  there, `z_bl`, stays the boundary of the sediment balance. `"normal"` puts the
  outlet at normal depth. If no water level is given, normal depth is assumed and
  a `BackwaterWarning` (`fluvtree.hydraulics`) says so.
- The fields `h` (flow depth) and `water_surface` are written to the network.
- Sediment leaves each cell at the transport capacity of its own cross-section.
  A self-formed channel keeps its banks at their threshold stress; a wall-bound
  or engineered channel takes its friction slope from the closure's flow
  resistance.
- **Known error:** a self-formed channel takes its width from the closure's
  equilibrium relation, which describes a channel shaped by normal flow. In a
  ponded reach that relation returns a channel that is narrower and deeper the
  lower the friction slope, although nothing there reshapes the channel. Trust
  `backwater=True` where the width is given (wall-bound or engineered). A
  solver that carries the channel width as a state is in development
  (`docs/PLAN-dynamic-width-build.md`).
- The flow is taken as subcritical. Supercritical flow and waterfalls are not
  treated; a warning is issued if a section's Froude number reaches 1.
- The solver chooses its own step length within each `dt` that is asked for.
  Where a channel meets its valley walls, that place moves as the bed evolves;
  one trial linear solve per step shows how far, and the step is shortened so
  that it crosses about one grid cell. A step that does not converge is retaken
  at half its length, and a step grows by at most 10 % over the one before
  (`docs/DESIGN-general-width.md`, Sect. 5a). `step_control=False` on
  `FiniteVolumeSolver.evolve` takes exactly one step per `dt`.

## Planned, not yet built

1. A working non-erodible bed, with an exponential taper of the transport
   capacity as the cover above the bedrock thins. `FixedBed` is at present a
   marker of intent, and does not yet hold a reach fixed.
2. A fix for BDF2 time stepping where the fluxes shut off: at a bedrock floor,
   a transport threshold, or base level (`docs/ISSUE-bdf2-overshoot.md`).

`docs/DESIGN-general-width.md` (Sect. 7 and 10) holds the plan.

## Documentation

- `docs/DESIGN-structure-and-naming.md` – package layout and the locked names
- `docs/fluvtree-engine-architecture.md` – canonical state, processes, and
  solvers
- `docs/DESIGN-general-width.md` – channel width, valley width, and the
  finite-volume solver
- `docs/GRLP-parity-and-gaps.md` – what of GRLP is and is not in FluvTree
- `docs/ISSUE-bdf2-overshoot.md`, `docs/ENHANCEMENT-*.md`, `docs/NOTE-*.md` –
  open issues, parked enhancements, and standing assumptions
- `CHANGELOG.md`

## Tests

The tests come in two tiers. The default tier is unit-like: each test checks
one mechanism on the smallest case that exercises it, in a few seconds at
most. The long tier (`@pytest.mark.long`) holds the whole runs: multi-year
evolves, comparisons with the base models, and stored references followed to
their end. Run the long tier rarely: before a push, and before a merge to
main.

```sh
python -m pytest -q                       # the default tier
python -m pytest -q --tier long           # the long tier alone (--tier all: both)
```

To run them in parallel, or only the subset for the work at hand:

```sh
python tests/run_tests.py                 # the default tier, about 70 s on 8 workers
python tests/run_tests.py --all           # both tiers, before a push or a merge
python tests/run_tests.py long            # the long tier alone
python tests/run_tests.py --list          # the named subsets and their files
python tests/run_tests.py transcritical   # one subset, default tier
python tests/run_tests.py flow long       # the long tier of one subset
```

Subsets are entries of `SUBSETS` in `tests/run_tests.py`; add one for a new
line of work. Each worker runs one thread of linear algebra, so `-j` (default
8) is the number of cores a run takes.

## License

GPL-3.0-or-later; see `LICENSE`.
