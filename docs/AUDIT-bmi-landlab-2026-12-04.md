STATUS: COMPLETE

# BMI / CSDMS / Landlab audit of FluvTree-backwater (feature/dynamic-width)

## Q1. Was BMI/CSDMS/Landlab compatibility a stated design intent? (verified in history)

Searches run in /home/awickert/models/FluvTree-backwater (483 commits, `git log --all`):
- `grep -i` for bmi|csdms|landlab|standard name|run_one_step|update_until|finalize in README.md, CHANGELOG.md, pyproject.toml, docs/*.md, src/: the only hits in FluvTree's own design are
  - docs/terrapin-grlp-coupling.md:86-122 "The BMI (drive TerraPIN from FluvTree)": a BMI for TerraPIN (`terrapin.bmi.BmiStandardTerrapin`, subclasses `bmipy.Bmi` when installed), using CSDMS-style names (`channel_bottom__elevation`, `valley__width`, `channel_solid_sediment__volume`). Line 101-102: "FluvTree can drive TerraPIN either through the BMI (one per node) or by calling StandardTerrapin directly -- the BMI just standardizes it." So BMI appears as the interface of a component FluvTree *drives*, not as FluvTree's own interface. Commit eeb746c 2026-07-26 "Add TerraPIN-GRLP coupling design note (scratch)".
  - docs/ENHANCEMENT-mechanistic-bedrock-erosion.md:101 cites SPACE as a "two-layer architecture precedent (Landlab)": a literature pointer only.
  - All other hits are in agent literature surveys (docs/analysis-existing-codes/, analysis-solver-literature/, 2026-11-28 onward) cataloging other codes.
- src/: zero hits for bmi, csdms, landlab, run_one_step, initialize/update/finalize as an interface (the two "initialize" hits are GRLP's Network.initialize).
- Pickaxe `git log --all -S`: "run_one_step", "standard name": no commit ever. "bmipy": only eeb746c. "Landlab": a22dc63, 99f1db1, f4f385b (the SPACE citation) and 5fe6c79 (survey). "BMI"/"CSDMS": eeb746c plus 2026-11-28..12-03 agent surveys.
- What IS there, and is Landlab-like in spirit without naming Landlab:
  - docs/fluvtree-engine-architecture.md:8-15 (2026-07-29, commit 5b0d188): "FluvTree holds what is. Its methods modify what is." ... "a process ... reads named fields off the graph, computes, and writes named fields back. No process owns state; the graph owns state". Lines 63-72: Process declares `reads`/`writes` and `step(G, dt)`; "Processes may hold parameters and cached index maps ... but never the canonical physical state -- that is always read fresh from G and written back to G."
  - ea09a3d 2026-08-03 "Network: reframe as holds-not-owns, add remove_*_field" (attach/read/modify/remove field API).
  - docs/fluvtree-engine-architecture.md:242-243 open item: "State schema. Pin the exact field names and where each lives (edge vs node) ... as a small written contract all processes obey." Never closed (no schema file found).
  - docs/DESIGN-structure-and-naming.md (locked 2026-07-30): naming rules for classes and modules; nothing on field names, units, or standard names.

Verdict (verified): there is no written statement that FluvTree itself targets BMI, CSDMS Standard Names or Landlab component conventions. There IS a written, explicit architectural contract (state lives as named fields on the network; processes read and write them and declare reads/writes; processes hold no physical state) that is structurally the same idea as Landlab components on a grid and is the precondition for a BMI wrapper. Inference: the owner's memory likely conflates (a) this contract, (b) TerraPIN's BMI, and possibly (c) intent held outside this repo (I did not read /home/awickert/models/FluvTree, as instructed, nor memory files beyond MEMORY.md).

## Q2. Current architecture and how it maps onto BMI and Landlab (verified in code, working tree at 1fc6a22 + uncommitted diff)

Paths below are relative to /home/awickert/models/FluvTree-backwater/src/fluvtree/.

State:
- `RiverNetwork` (network.py:32) wraps a `networkx.DiGraph`. Segment fields are per-segment arrays in the edge attribute dict (`set_segment_field` / `get_segment_field` / `remove_segment_field`, network.py:190-204); node fields are scalars in node dicts (206-217); model-wide values in `graph.graph` (`t`, `Q_s_0`; network.py:115, scheduler.py:59). `from_arrays` (79-117) stamps `x, z, Q, B` on segments and `S0`, `x_bl`, `z_bl` on nodes.
- No field registry: no units, dtype, location, intent or description stored anywhere as data. Units exist only in docstrings. No global, public node ordering: each solver builds its own (`self._segs`, `self._starts`, solvers/base.py:62-70).
- Model time `t` [s] lives on the graph (model.py:53-56). Note two writers: solvers advance it (solvers/base.py:169-172, diffusion.py:428) and `Scheduler.step` then overwrites it (scheduler.py:57-59). Consistent today, fragile.

Processes:
- `Process` (processes/base.py:18-57): class attributes `reads`/`writes` (names only), deferred `bind(network)` -> `_on_bind()` builds the cache, `step(dt, nt=1)`.
- `FluvTree` (model.py:24) holds network + `Scheduler`; `add(process)`, `run(dt, nt=None, until=None)`; `Scheduler.step(dt)` runs each `process.step(dt)` in order (scheduler.py:47-60).
- `DiffusionProcess` (processes/alluvial.py:56) binds `FiniteVolumeSolver` or `DiffusionSolver` in `_on_bind` (183-188); declares reads `x, z, Q, B, S0, x_bl, z_bl, b_engineered` and writes `z, b, wall_bound, h, water_surface` (115-118). FiniteVolumeSolver and DiffusionSolver pull `z` from the network at the start of every `evolve` and push it back at the end (finite_volume.py:344, 388-391; diffusion.py:377, 426): this honors the "read fresh, write back" contract.
- `x, Q, B` are read once at solver construction, by design "Constant-in-time reach state" (solvers/base.py:66-69).

BMI mapping (BMI 2.0 function names as in `bmipy.Bmi`; from my knowledge of the spec, not re-checked against the spec text in this session):
| BMI | FluvTree today |
|---|---|
| initialize(config_file) | none; construction in Python (`build_network`, `FluvTree(net)`, `add`). No config-file path. |
| update() | none; `FluvTree.run(dt, nt=1)` needs `dt` each call; no stored time step. |
| update_until(t) | `FluvTree.run(dt, until=t)` (model.py:77-98): close. |
| finalize() | none (nothing to release; trivial). |
| get_current_time / get_time_units | `FluvTree.t`, seconds (docstring only). start/end time, time step: none stored. |
| get_input/output_var_names | partly: `Process.reads` / `writes` per process; no model-level union, no names for EvolvingChannelSolver at all. |
| get_var_units / type / itemsize / location / grid | none (no metadata). |
| get_value / set_value | possible via concatenating `get_segment_field` over a segment order; no public order. `set_value` on `Q`, `B`, `x` would be ignored after construction (base.py:67-69); on `z`, `thalweg`, `b` it would be ignored and overwritten by EvolvingChannelSolver (see Q3). |
| get_value_ptr | blocked in practice: `set_segment_field` replaces the array object each write (e.g. finite_volume.py:586-591, evolving_channel.py:2346 `.copy()`), so a pointer goes stale. |
| grid functions (unstructured: node_count, edge_count, edge_nodes, get_grid_x) | none; topology is a networkx graph; the per-segment interior nodes and the junction nodes are two node sets (reach-assembly convention, network.py:219-230). |

Landlab mapping (component conventions as I know them: subclass `landlab.Component`, `_name`, `_info` dict of fields with `dtype`, `intent`, `optional`, `units`, `mapping`, `doc`; `run_one_step(dt)`; fields in `grid.at_node[...]` / `grid.at_link[...]`; I believe `NetworkModelGrid` exists for networks of nodes and links, not re-verified here):
- `Process.step(dt)` is `run_one_step(dt)` under another name; `reads`/`writes` is a names-only subset of `_info`.
- Fields are per segment in edge dicts, not flat arrays per element type; a wrapper would need a node/link grid built from the global node order.

There is no BMI class, no Landlab component, no dependency on `bmipy` or `landlab` anywhere in src/ or pyproject.toml (grep, verified).

## Q3. Drift in the last ten days (verified)

`git log --since=2026-11-24`: 339 commits on the branch. Source files touched: `solvers/evolving_channel.py` in 72 commits; `processes/` in 7 (all on or before 2026-11-28: last is cffe05a, 2026-11-28); network.py, model.py, scheduler.py, __init__.py in none. EvolvingChannelSolver was created in 17a9b75 (2026-11-27) and has grown to 2,346 lines without touching the process layer.

Findings in solvers/evolving_channel.py:
1. Not reachable through the front door. Not exported from solvers/__init__.py (lines 20-28 list DiffusionSolver, FiniteVolumeSolver, LongProfileSolver, AdvectionSolver only); no Process binds it (grep of processes/: no "EvolvingChannel", no "Xi"). 68 direct constructions `EvolvingChannelSolver(` in tests/*.py. It cannot be `FluvTree.add`-ed or scheduled with other processes.
2. State lives on the solver, not the network. Network fields are read only at construction: `z` via `_pull_z` (482), `thalweg` (489) and `b_engineered` (503) in `_read_initial_channel`. `evolve` (1527-1562) never re-reads them; it runs on `self.z_f`, `self.z_t`, `self.b`, `self.h` and writes all of them back at the end via `_write_fields` (2337-2346). Consequence: any other process (uplift, Rule, a coupled TerraPIN, a BMI set_value) that changes `z`, `thalweg` or `b` between steps is silently overwritten. This breaks the written contract in docs/fluvtree-engine-architecture.md:70-72 ("never the canonical physical state -- that is always read fresh from G and written back to G"), which FiniteVolumeSolver still honors.
3. Solver-only state never written to the network: `_closed` (which cells have no channel), `_cut` (accumulated lowering of channel-less cells), `_supply` (head supply), `last_*` diagnostics. `_closed` and `_cut` are physical state needed to restart a run; a network snapshot cannot reproduce the solver.
4. Behavior controlled by private attributes set after construction: 45 distinct `self._name =` assignments in `__init__` (lines 271-480), many of them documented in comments as options or "trials", e.g. `_energy_form` (411), `_friction_fit` (421), `_outlet_fit` (430), `_face_rule` (439), `_face_ratio` (464), `_energy_floor` (395), `_switch_between_steps` (358). Assignment counts in tests/ and docs/ scripts: `_energy_floor` 17, `_friction_fit` 16, `_face_kappa` 13, `_width_relaxed` 13, `_floodplain_relief` 13, `_outlet_fit` 11, ... (grep of `.<name> = `). Defaults of the documented model (e.g. `_face_rule = "law"`, `_energy_form = "step"`) are therefore not visible in the constructor signature; a config file for BMI `initialize` has nothing public to name.
5. `solve_flow` (uncommitted, 1789-1876): a useful public entry point, but (a) it sets `_energy_floor`, `_friction_fit`, `_outlet_fit` on the object temporarily and restores them (1847-1859), the same private-switch pattern; (b) it returns a dict of arrays in the solver's private concatenated node order, with no exposed order or coordinates; (c) with `store=True` it calls `_write_fields` (1871-1873), which writes all eight fields (`z, thalweg, b, bank_height, h, water_surface, overbank, Q_s_channel`), not just `h` and `water_surface` as its docstring says (1822-1824); (d) outputs `velocity`, `friction_slope`, `energy_head`, `froude`, `supercritical`, `floored` exist only in the return dict, never as fields.
6. Field names: `z` is the bed (= valley floor) in FiniteVolumeSolver and GRLP, but the floodplain surface in EvolvingChannelSolver, whose bed is `thalweg` (docstring lines 168-169); a process that reads `z` as the bed would read the floodplain; `b` is the width of the face below a node in FiniteVolumeSolver (finite_volume.py:575-587) and the node's own channel width in EvolvingChannelSolver; in a closed cell `b` "is then a label and not a channel's width" (docstring line 265). `Q_s_channel` here versus `Q_channel` in hydraulics.py:562. No name is a CSDMS Standard Name; none was ever claimed to be (Q1).

## Q4. Gap list, ordered by cost of fixing later (most expensive first)

(a) Would block a BMI wrapper
1. State held on the solver, not read back from the network (evolving_channel.py:480-505 read once; 1527-1562 evolve; 2337-2346 write). BMI `set_value` then `update` would be silently undone. Cost grows with every new state variable added to the solver. Smallest change: at the top of `evolve` (and `solve_flow`), pull `z`, `thalweg`, `b` from the network (as finite_volume.py:344 does for `z`), and write `_closed`/`_cut` (or the quantities they derive from) as fields so that a network snapshot is a complete state.
2. Behavior set by private attributes after construction (evolving_channel.py:316-470; `solve_flow` 1847-1859). BMI `initialize(config_file)` needs every model choice to be a named, public parameter. Smallest change: promote the switches that define the documented model (`face_rule`, `energy_form`, `friction_fit`, `outlet_fit`, `energy_floor`, `switch_between_steps`, ...) to keyword arguments with today's defaults; leave true throwaway trials private but list them in one place. Each new test that assigns `_x` directly adds rewrite cost (the grep in Q3 item 4 finds over 250 assignments to private attributes in tests/ and docs/ scripts, including monkeypatched methods such as `_newton` and state such as `_closed_fixed`).
3. No process wrapper for EvolvingChannelSolver (not in solvers/__init__.py:20-28; no Process binds it). Smallest change: an `EvolvingChannel(Process)` (name by mechanism per DESIGN-structure-and-naming.md rule 3) with `reads`/`writes`, binding the solver in `_on_bind`, `step` calling `evolve`; tests may keep direct construction.
4. No stored time step or `update()`: `FluvTree.run` needs `dt` per call (model.py:77). Smallest change: optional `dt` on `FluvTree`, `run()` with no args = one step. BMI time functions follow.
5. No public flat node order or grid description. Smallest change: one method on `RiverNetwork` returning the global node order (segment, start, length) and coordinates, used by every solver instead of each building its own (base.py:62-70), and a `get_field(name)` / `set_field(name, flat)` pair that concatenates and splits.
6. Field arrays replaced on each write (`.copy()` into `set_segment_field`), so `get_value_ptr` cannot be honored. Cheap to change later (write in place with `[:] =` where the field exists); low priority. I am not sure whether BMI tooling (e.g. babelizer / pymt) requires `get_value_ptr`; check before relying on it.

(b) Would block a Landlab component wrapper
7. Items 1-3 above apply equally (a Landlab component reads its fields from the grid each `run_one_step`).
8. Fields live per segment in networkx edge dicts and junction scalars on nodes, two node sets (network.py:190-230), not flat arrays per grid element. A wrapper on `NetworkModelGrid` (I believe it exists; verify) would map interior nodes to grid nodes and copy in and out each step. Smallest change now: keep all solver state as flat node arrays in the global order (already true inside solvers), so the copy is a concatenate/split.
9. `reads`/`writes` hold names only. Landlab `_info` wants units, dtype, mapping (node/link), intent, optional, doc. Smallest change: replace the tuples with a dict per process in `_info` form (see (c)).

(c) Naming and metadata only
10. No field registry. Smallest change: one module (e.g. `fluvtree/fields.py`) with a dict per field name: units, location (segment-interior node / junction / model), dtype, description, optional CSDMS Standard Name. Processes reference it.
11. Overloaded names: `z` (bed vs floodplain), `b` (face width vs node width vs label in a closed cell), `Q_s_channel` vs `Q_channel` (hydraulics.py:562). Decide one meaning per name; for the evolving channel, `z` as floodplain and `thalweg` as bed is the riskiest because every older process reads `z` as the bed.
12. No CSDMS Standard Names. Short names are fine internally; map them in the registry. Candidate standard names (UNVERIFIED, check against the CSDMS list): Landlab's own `topographic__elevation`, `surface_water__discharge`, `surface_water__depth` are ones I am confident Landlab uses; TerraPIN already uses `channel_bottom__elevation`, `valley__width` (docs/terrapin-grlp-coupling.md:93-96).
13. Two clock writers (solvers/base.py:169-172 and scheduler.py:57-59). One writer.

## Rules for new code from today (specific to this codebase)
1. Every new physical state variable is a network field, written every step and read back at the start of the next; the solver may cache derived things, never state (engine-architecture.md:70-72).
2. No new behavior switch as a private attribute set from outside. A model choice is a constructor keyword with a default; a throwaway trial is private, listed in one block, and never assigned from tests that are meant to survive.
3. A new public method (like `solve_flow`) reads its inputs from the network and returns or writes named fields on the network in segment form, not a dict in the solver's private order; if it returns a dict, keys are field names in the registry.
4. Each new field name gets one entry in the registry (units, location, meaning) in the same commit; never reuse a name with a second meaning.
5. Anything a user should run goes behind a `Process` with `reads`/`writes` and is exported from `fluvtree`; direct solver construction is for tests.
6. Do not add a BMI or Landlab dependency now; keep the shape such that a thin wrapper is possible.

STATUS: COMPLETE (line 1 updated)
