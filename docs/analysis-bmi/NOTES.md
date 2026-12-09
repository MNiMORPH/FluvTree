COMPLETE (both parts)

# BMI wrapper for FluvTree: working notes

Branch feature/bmi (worktree ~/models/FluvTree-bmi), from feature/door3 at 417b1f7.
Environment: conda env `fluvtree-landlab` (bmipy 2.0.1, landlab 2.10.1); bmi-tester 0.5.10
installed there with pip (pulled standard-names 0.2.9, model-metadata 0.8.2, pytest-dependency 0.6.1).

## Decisions (each a proposal for AW)

1. Global node order: segments in `segment_ids` order (sorted ids, the order every solver already
   concatenates in, solvers/base.py `_starts`), each segment's interior nodes upstream to
   downstream, then ONE base-level node last (the outlet junction, carrying `x_bl`, `z_bl`).
   Channel heads and confluences carry no x or z in FluvTree, so they are not grid nodes.
2. Edges: edge k runs from node k to the node below it (next node in its segment; the first node of
   the segment below at a confluence; the base-level node from the mouth's last node). So there are
   n_interior edges, and edge k's tail is node k. FluvTree's `b` (the width of the face below a node)
   is then an edge quantity, with the same array.
3. Standard names: checked against the CSDMS list shipped in standard-names 0.2.9
   (names-2.0.0.txt and 0.8.x). See the table in src/fluvtree/bmi.py.
4. Coordinates: planform x, y from the config when given; else x = along-stream x and y a
   schematic lane per segment (as fluvtree.plot's planform), because y = 0 puts the nodes of two
   tributaries on top of one another and Landlab's graph then cannot be built.
5. get_value_ptr: a read-only array that the wrapper refreshes in place after initialize, every
   update and every set_value; writes go through set_value. FluvTree replaces field arrays when it
   writes them, so a pointer into the network would go stale.

## Log
- 04e23e4 RiverNetwork.node_order / get_flat_field / set_flat_field (+ test in test_network_substrate.py).
- bbf62c9 src/fluvtree/bmi.py: BmiFluvTree, build_from_config, network_model_grid.
  Found while testing: NetworkModelGrid sorts the coordinate arrays passed to it IN PLACE, so the
  first node map came out as the identity; fixed by passing copies (before the commit).
- Example configs examples/bmi/sand_Y.yaml (arrays, Y network with planform) and
  sand_rock_table.yaml (+ synthetic nodes_example.csv, force-added past the *.csv ignore).
- bmi-tester first run: 3 failed (grid 1 type "points" is not in bmi-tester's VALID_GRID_TYPES).
  Grid 1 made "unstructured" with no edges. Then:
    cd examples/bmi; PYTHONPATH=../../src bmi-test fluvtree.bmi:BmiFluvTree --root-dir . --config-file sand_Y.yaml
    sand_Y.yaml:           27 passed, 17 skipped
    sand_rock_table.yaml:  29 passed, 17 skipped
  (skip reasons not inspected)
  After channel_reach__length was added: sand_Y 27 passed / 17 skipped, sand_rock_table 29 / 17.
- Coordinator's NMG findings adopted: flow__receiver_node from the BMI edges (Landlab orients links
  by angle), outlet FIXED_VALUE, y matched after Landlab's 6-decimal rounding, channel_reach__length
  (edge output) -> at_link "reach_length". On sand_Y: reach_length 1000 m on every link, Landlab's
  length_of_link 1250 m on the tributaries (planform chord).
  NOT done: the cell length as an at_node field. FluvTree's cell length is the FiniteVolumeSolver's
  private _Lcell (width-weighted at a confluence, half the ghost spacing at a head); exposing it
  needs a public accessor on the solver, outside this brief.
- YAML: PyYAML (YAML 1.1) reads 3.15576e7 (no sign in the exponent) as a STRING. Found when the
  test passed the config's time_step to FluvTree.run. Fixed in _read_config (any such string is made
  a float); test test_exponent_without_sign_is_a_number.
- tests/test_bmi.py: 7 passed (fluvtree-landlab), 6 passed + 1 skipped (base: no landlab).
  Bites: RiverNetwork.node_order walking segments reversed -> test_bmi_run_is_the_direct_run fails
  (and grid, round-trip, update_until); unsigned-exponent conversion off -> the 6e0 test fails
  (TypeError). Both restored from scratchpad copies; git status clean in src afterwards.
- Landlab demo docs/analysis-bmi/landlab_demo.py, output landlab_demo_output.txt (about 2 s).
- Whitewater check (config in the session scratchpad, whitewater_bmi.yaml; nodes_Middle.csv, every
  10th row from the mouth, SandBed unconfined with rock on A, K 1e-12 arbitrary): 571 nodes, median
  spacing 116.57 m, base level at x 66473.36 m (z 200.9 m), one 100-yr update in 0.01 s;
  NetworkModelGrid built; Landlab chord / FluvTree spacing median 0.896, min 0.367 (the coordinator
  reported a median 8.9 % shorter at DX 100 m: consistent). The head row is not kept: "every" counts
  from the mouth, so the first node is 54.14 m below the head.
- First default tier (base python, -j 2, at e.g. commit "Tests for the BMI"): 1225 passed, 0 failed,
  1 skipped or expected to fail, 250 s.
- AW's decisions (2026-12-09, via coordinator), applied:
  1. Planform coordinates on the network: optional segment fields map_x, map_y (outlet node fields
     for base level); the BMI builders write them, the grid reads them; fallback unchanged.
  2. channel_reach__length -> channel_centerline__node_spacing (BMI), at_link channel_node_spacing
     (Landlab): not "reach_length", which in NST is a sediment-storing link.
  3. NST's links-as-reaches not implemented.
  4. Cell length per node: FiniteVolumeSolver.cell_length (new public read-only property over
     _Lcell) -> BMI channel_cell__length (node; NaN at base level) -> at_node channel_cell_length.
     Definition stays the solver's (half ghost spacing at a head, width-weighted at a confluence);
     the head's ghost half is the solver's present choice, open for AW. Offered only where the
     process's solver has cell_length (FiniteVolumeSolver: confined, or rock); not for StreamPower
     or the DiffusionSolver (which builds its node lengths locally in evolve).
  On sand_Y: cell length 1000 m everywhere but the confluence cell, 1250 m
  ((2 x 500 x 300 + 500 x 400) / 400, test_cell_length).
- bmi-tester after these: sand_Y 29 passed / 17 skipped; sand_rock_table 31 passed / 17 skipped.
- tests/test_bmi.py: 8 passed (fluvtree-landlab).
- Final default tier (base python, -j 2, after the cell-length commits):
  1226 passed, 0 failed, 1 skipped or expected to fail, 246 s.

# Part 2 (feature/bmi-2): several processes, checkpoint/restart, cell length, time units

COMPLETE

Branch feature/bmi-2 (worktree ~/models/FluvTree-bmi2), from feature/door3 at 30778f1. AW chose
items 5 (several processes per configuration), 6 (checkpoint/restart with the BDF2 history),
8 (cell length for StreamPower and the DiffusionSolver), 9 (time units); 5 and 6 critical.
Start: tests/test_bmi.py 8 passed (fluvtree-landlab).

## Log
- Probe (scratchpad probe_pickle.py): a FluvTree model built from sand_Y.yaml or
  sand_rock_table.yaml pickles whole (6500 and 6843 bytes after 3 steps); after unpickling, the
  processes and solvers share the one network object; 3 more steps on the copy and the original
  are bit for bit equal. A lambda as base_level: PicklingError.
- Decision (proposal): checkpoint = pickle of {"format": "FluvTree checkpoint", "version": 1,
  "fluvtree": package version or None, "model": the FluvTree}. FluvTree.save(path) writes
  path.part and os.replace()s it onto path (a stop while saving leaves the old checkpoint
  whole); FluvTree.load(path) (classmethod) checks the tag and the version. Unpicklable process
  or solver attributes are named in a TypeError (e.g. processes[0].base_level). Module-level
  functions pickle by name. stdlib pickle only (no cloudpickle dependency).
- b5314a3 tests/test_checkpoint.py (base python): 10 passed in 0.76 s. 2N = N + save + load + N
  bit for bit for confined SandBed, rock, backwater, unconfined (DiffusionSolver), StreamPower.
  Bite: history dropped on the restored solver (_zold2, _dt_prev = None) -> differs, for
  confined, rock and unconfined (part of the suite).
- Item 5, several processes. Schema (proposal): top-level `processes:`, a list of
  `{process: Name, parameter: {...}}`, run in list order each step (FluvTree(net, [p0, p1, ...])
  = FluvTree.add in order). The one-process form (`mode: process` + `parameter:`) is unchanged;
  both at once is a ValueError. Variable table: the union of each process's names, each once, in
  first-met order. Conflicts: none in a value, since every process shares the one network; an
  input set through the BMI is read by every process that reads that field, and an output is
  read off the network after the step (what the last writer in run order left). The one output a
  process computes instead of writing (channel_cell__length) comes from the last process in run
  order that offers it (`_owner`). Example examples/bmi/sand_streampower_Y.yaml (SandBed then
  StreamPower K 1e-9 on the Y network; a demonstration, not a calibrated model).
  Note: StreamPower changes the bed SandBed wrote, so SandBed's BDF2 history restarts every step
  (its _restart_where_changed sees a bed it did not write): first-order in time for SandBed in
  this pairing. That is existing solver behavior, not changed here.
- Tests: test_two_processes_run_in_order (BMI = direct FluvTree with SandBed then StreamPower, bit
  for bit; SandBed alone differs; names unique, same set as SandBed alone since StreamPower adds
  none), test_process_list_and_single_form_not_both. test_bmi.py 10 passed. Bite: processes built
  in reverse order -> test_two_processes_run_in_order fails; restored, cmp identical to the copy.
- 18d5414 FluvTree.save(path, extra=None); fluvtree.model.read_checkpoint(path) -> (model, extra).
- Item 6 in the BMI (proposal names): BmiFluvTree.save_state(path) = model.save(path,
  extra={"bmi": {time_step, start_time, end_time}}); BmiFluvTree.load_state(path) in place of
  initialize; or initialize from a configuration whose input is only `checkpoint: path`
  (relative to the YAML; a numerical section overrides the saved time step and end time; any
  other section is a ValueError). initialize refactored: _build(cfg, root) and _setup(model, dt,
  end_time, start_time).
- Tests (test_bmi.py, 15 passed): test_checkpoint_restart_is_bit_for_bit on sand_Y,
  sand_rock_table and sand_streampower_Y: 3 steps, save_state, NEW BmiFluvTree, load_state (and
  a second via initialize with input: checkpoint), 3 steps = 6 steps in one run, every output
  array bit for bit; test_checkpoint_without_history_differs (bite on the restored solver);
  test_checkpoint_config_takes_nothing_else.
- Live bite on the save path: FluvTree.save made to clear every solver's _zold2/_dt_prev in the
  saved copy -> 6 failed, 2 passed of the bit-for-bit tests (test_bmi sand_Y, sand_rock_table;
  test_checkpoint backwater, confined, rock, unconfined). The 2 that pass: StreamPower (no BDF2
  history) and the SandBed+StreamPower pair (SandBed restarts its BDF2 every step there, verified:
  after the StreamPower step the network bed != solver._z_written). model.py restored from a
  scratchpad copy; git diff empty.
- Item 9, time units (2c678dc). get_time_units was already "s" and stays; FluvTree's internal
  units unchanged. Schema additions (proposal): `numerical: time_units: <unit>` (the unit of plain
  numbers in time_step and end_time) and time_step / end_time as text with a unit ("100 yr",
  "0.1 kyr"; the text's unit wins over time_units). Units (proposal): s, min, h, hr, d, day, yr,
  a, year, kyr, ka, Myr, Ma; the year is the Julian year, 365.25 d = 3.15576e7 s (the value
  the example configs already used). Only the numerical section is converted: process parameters
  (uplift, K, ...) stay SI per second, documented in the module docstring. Coupler helpers
  (proposal names): fluvtree.bmi.to_seconds(value, unit="s"), from_seconds(seconds, unit),
  table fluvtree.bmi.TIME_UNITS. Also applies to the numerical overrides of a checkpoint config.
- test_time_units_in_the_configuration (three spellings give dt 3.15576e7 s, end 3.15576e9 s;
  one update in years equals the seconds config bit for bit). Bite: conversion removed ->
  fails (assert 1.0 == 3.15576e7); restored with git checkout of the committed file.
- Item 8, cell length. 02464ef DiffusionSolver.cell_length (read-only property, additive; no
  arithmetic of evolve changed): with a width_mode, _node_area / B (the storage area the
  face-flux assembly divides by, _face_terms); on GRLP's stencil (no width_mode), which stores
  no lengths, the length its terms imply, (x_down - x_up)/2 with the head ghost one spacing up and
  x_bl below the outlet, and at a confluence _land_area / B. Same definition as
  FiniteVolumeSolver.cell_length. tests/test_cell_length.py (base python, 4 passed): by hand on an
  uneven Y (head 900 / 1000 m, tributary ends 1000 / 950 m, confluence (2 x 500 x 300 +
  600 x 400) / 400 = 1350 m, outlet 1250 m); width mode L x B = _node_area (rtol 1e-15); GRLP
  confluence L x B == _land_area exactly; FV, GRLP stencil and width mode agree (rtol 1e-14).
  (My first hand values for the tributary ends were wrong, 750 / 700; the code was right.)
  Bite: confluence override removed -> 2 of 4 fail; restored (cmp).
- StreamPower: no storage, so a cell length is not a quantity of its physics; offered anyway
  (proposal) as the length each node stands for, for couplers (e.g. Landlab at_node), from
  the network with the same definition (bmi._geometric_cell_length; uses B for the confluence
  weighting; B is always on a BMI-built network). Owner rule among several processes: the last
  process whose solver holds cell_length; StreamPower's geometry only where none does.
  test_cell_length_for_every_process_kind: unconfined SandBed and StreamPower equal the confined
  SandBed's lengths on sand_Y (rtol 1e-14; includes the 1250 m confluence), NaN at base level;
  the SandBed+StreamPower pair reads SandBed's solver. Bite: geometric confluence weighting
  removed -> fails; restored (cmp).
- 32ed47f model.py module docstring: save/load in the front-door example.
- bmi-tester 0.5.10 (fluvtree-landlab), from examples/bmi:
    PYTHONPATH=../../src bmi-test fluvtree.bmi:BmiFluvTree --root-dir . --config-file <cfg>
    sand_Y.yaml:              29 passed, 17 skipped (before: 29 / 17)
    sand_rock_table.yaml:     31 passed, 17 skipped (before: 31 / 17)
    sand_streampower_Y.yaml:  29 passed, 17 skipped (new)
- Default tier with /usr/bin/python3 (numpy 1.26.4, scipy 1.11.4), -j 2: 1229 passed, 5 failed,
  403 s. The 5 are hash/bit-identity tests (test_floodplain_relief, test_rock_under_alluvium,
  test_scaled_depth, test_relief_floor, test_section_below) and fail the same way on the
  untouched base 30778f1 (temporary detached worktree); with /home/awickert/anaconda3/bin/python
  (numpy 2.4.6, scipy 1.16.3) all 5 pass on the base. So "base python" is the anaconda base: the
  hashes are tied to that numpy/scipy. Not caused by this branch.
- Not exercised by a test: a checkpoint taken while step control has shortened a step
  (FiniteVolumeSolver._sub_next < dt). It is pickled with the rest of the solver's __dict__.
- Default tier with /home/awickert/anaconda3/bin/python, -j 2: 1250 passed, 0 failed, 1 skipped
  or expected to fail, 407 s. fluvtree-landlab: test_bmi.py + test_checkpoint.py +
  test_cell_length.py 31 passed.
