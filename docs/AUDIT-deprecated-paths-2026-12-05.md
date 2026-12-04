STATUS: COMPLETE (see end)

# Deprecated-code audit, FluvTree-backwater (feature/dynamic-width)

Repository read: /home/awickert/models/FluvTree-backwater at e193884 (branch feature/dynamic-width, clean).
Nothing in the repository was changed. Scratch copies: gc/base (HEAD via git archive: src, tests,
docs/analysis-stage2-benchmark/rivers.py with its two absolute paths pointed at the copy) and gc/rm (removals).

## Baseline (verified)
- Unmodified copy, `python tests/run_tests.py all`: 579 passed, 0 failed, 113 s (gc/baseline.txt).

## Findings confirmed so far (verified by reading code / grep unless marked INFERRED)

### Side findings in the tests
- docs/analysis-stage2-benchmark/rivers.py is a shim: it puts the ABSOLUTE paths
  /home/awickert/models/FluvTree-backwater/src and .../tests at the front of sys.path and re-exports
  tests/test_dynamic_against_base.py. Six test files import `rivers` from docs (test_dynamic_confluence,
  test_dynamic_runs, test_capacity_partition, test_channel_blend, test_width_relaxation, test_three_cell_face).
  In any other checkout (main worktree, a clone, CI) those six files test the FluvTree-backwater src, not their
  own, or fail to import. Remedy: import from test_dynamic_against_base directly (as test_face_sections,
  test_arrival_rule already do); `rivers` then stays a record under docs.
- test_three_cell_face.py::test_the_law_face_carries_a_width_no_more_than_twice_the_cells_own replaces
  `_unit_sediment_discharge` on the SHARED module-level closure RIVERS["sand"]["c"] and never restores it.
  Harmless under run_tests.py (one file per process, and it is the last test in its file); in a plain
  `pytest tests/` run every later test that uses the sand river would get a unit load.
- test_capacity_partition.py::test_jacobian_matches_differences_of_the_residual pins centered + section
  because, its docstring says, "the three-cell face (the default) gives a negative load there, and the solver
  refuses the state". Both halves of that reason are gone (negative-load refusal removed in b9cbdfe; FRAME:
  the law face carries ratios and cannot give a negative load).
- pyflakes: unused imports in tests: test_stream_power_source (pytest, sweep_order, incise_n1_step),
  test_flow_after_edit (NT), test_explicit_rule (pytest), test_plot (pytest), test_alluvial_process
  (RiverNetwork), gravel_river/generate_reference (B).

### Code facts (verified by reading src at e193884)
- `_system` returns a residual on every path (no "no residual" return left). `_reduced` returns None only
  where the width is not finite, and only `_width_root` returns nan (`return np.where(bad, np.nan, b)`);
  `_width_relaxation` has no nan return. So after `_width_root` goes, the `res is None` branches of `_newton`
  and the "cannot leave its present state" error in `_march` become guards that no path reaches (INFERRED from
  reading: a nan section could still reach them).
- `_face_depth` is NOT face-rule-only: `_nucleus` (channel forming, live) calls it. Keep it (perhaps rename).
- `_face_slope` feeds only the "section" rule (`Sf` is unused by "law"); tests call it only to fill the
  argument of `_faces`.
- `_w_up` stays: `_q_share` (law face below a confluence) is built from it. `_L_up` and `Lc2` serve only
  the centered energy form.
- Keys of `_section`'s dict: `Rf` is read nowhere (src or tests). `X` is read only by the rate-form exchange
  (`_exchange_relaxed = False`). `top`, `lift`, and `phi` serve only `sediment_partition="rouse"`
  (`_arriving`'s sideways rule and its Jacobian), yet `closure.load_above` (a quadrature) is evaluated in every
  `_section` call under the default "capacity" rule. `bank_seen`, `chi` serve channel_blend (and tests).
- Set and never read anywhere: `_last_bracket` (evolving_channel.py:2369). `_last_a` (1479) is read only by
  docs/analysis-gravel-threshold/long_step_probe.py (a record).
- Unused elsewhere (pyflakes / grep): `GraduallyVariedFlow._section_derivatives` (hydraulics.py:276, no caller
  in src, tests, docs), `generate/topology._upstream_IDs` (line 37, no caller), `processes/grlp.py` imports
  numpy and RiverNetwork unused, `solvers/diffusion.py:181` local `p` unused.
- `BackwaterWarning` is LIVE: GraduallyVariedFlow warns with it on Froude >= 1 (hydraulics.py:383) and on
  non-convergence (423); DiffusionProcess warns with it when water_level is given without backwater
  (alluvial.py:154; tested in test_backwater.py:330). It never served the missing-water-level case alone.
- `StreamPower(U=...)`: "Kept for compatibility" (stream_power.py:41-42); passed by every test in
  test_stream_power.py (5) and test_stream_power_source.py (U=0.0 beside uplift, and U alone).
- `build_network = RiverNetwork.from_arrays` re-export, "Kept here because much of the suite builds test
  networks with it" (processes/__init__.py:16-19): 85 uses in tests, 3 example files, exported in
  fluvtree.__all__.
- Root conftest.py (puts src on sys.path, filters the valley_confined warning) is not in my scratch copies;
  the baseline still gave 579 of 579 there.

### Duplicated test helpers (verified by reading)
- The sand evolving-channel solver `EvolvingChannelSolver(net(r, 2.0), r["c"], Xi, k_w=k_w_for_widening_time(r, banks))`
  is built four times: test_arrival_rule._sand_solver, test_face_sections._sand_solver, test_three_cell_face._sand,
  test_debord._sand_solver. The gravel + tapered Wong-Parker solver twice: test_capacity_partition._solver,
  test_channel_blend._solver. One helper in test_dynamic_against_base (beside `net`) would serve all six.
- The gravel test river (X = linspace(0, 100 km, 101), X_BL, Q, S0, B, YR) is defined three times:
  test_evolving_channel (_net), test_dynamic_guard (_gravel_river), test_dynamic_against_base RIVERS["gravel"]
  (whose comment says it is "the river of test_evolving_channel.py"). test_dynamic_runs._sand_river rebuilds
  `net` with another supply.
- test_three_cell_face._sand(**options) uses setattr for "the trial options": after the energy form and face
  rule go, setattr of a removed name would create a new attribute silently. Worth making it raise on an unknown
  name (hasattr check) whatever else is done.

## Removal trial on the scratch copy gc/rm (verified)
Removed together in src (patch scripts gc/patch_src.py, gc/patch_tests.py; diffs gc/rm_src.diff, gc/rm_tests.diff):
`_energy_form` with the centered form (`_L_up`, `Lc2`, centered branches of `_system`, `_energy_rows`,
`_energy_atoms` and both Jacobians), `_face_rule` "section" and "centers" with `_face_upwind` and `_face_slope`
(`_faces` called with Sf=None), `_width_relaxed` with `_width_root`, `_exchange_relaxed` (the rate-form branch
and its Jacobian terms), `_face_fit`, `_friction_weight` (literal 0.5 in two places), `_last_bracket`, `_last_a`;
elsewhere `_section_derivatives`, `_upstream_IDs`, grlp's two imports, diffusion's local `p`.
evolving_channel.py 2532 -> 2315 lines (257 lines out of src, 25 in). Docstrings and comments naming them were
NOT rewritten (module docstring lines 24-37, 63-84, 106-113; `junction` parameter; `_energy_rows`,
`_energy_atoms`, `_faces`, `_width` docstrings) and four unused locals remain (pyflakes).
Tests changed: test_face_sections (4 tests out; the conservation test kept on the defaults, passes),
test_evolving_channel (test_width_relaxes_at_the_widening_time out; one assert line), test_exchange_relaxed
(test_the_row_stays_small... out; F0 now from `_state(0.0)`, the Xi = 0 equality line out; the other two pass),
test_three_cell_face (the "centers" condition-number assert out; option names dropped), test_junction_level
(centered-raises half out), test_mixed_regime_flow (the `_face_fit=False` bite half out), test_dynamic_runs and
test_width_relaxation (assert of the flag out), test_arrival_rule (`_width_relaxed = False` line out: still
passes), test_dynamic_confluence/test_capacity_partition/test_arrival_rule (`_face_slope(...)` -> None).
Result: `run_tests.py all` 572 passed, 1 failed of 573 (579 less the 6 tests removed).
The one failure is my re-pointing, not a removal: test_capacity_partition::test_jacobian_matches_differences_of_
the_residual run on the defaults (law face, step) instead of section + centered misses by 1.6e-12 against a
column of 1.0e-8 in one block (1.6e-4 relative, tolerance 1e-4). Under the removal that test either goes with
the section rule or is re-pointed with the owner's tolerance; NOT investigated further.

## Verdicts
REMOVE WITH TESTS (record settled; trial above passes):
1. `_energy_form = "centered"` (+`_L_up`, `Lc2`; ~55 lines + docstrings). Record: FRAME top (stalled the sand
   backwater at 10 yr), CHECKLIST 515-603, analysis-energy-forms/, analysis-fixed-width/. Tests: test_face_sections
   (whole file but the conservation test), test_capacity_partition Jacobian test (pinned there), junction half.
2. `_face_rule` "section"/"centers" + `_face_upwind` + `_face_slope` (~80 lines). Record: CHECKLIST 547-571,
   764ff; test_three_cell_face shows the two-cell mean face ill-conditioned under the step form (cond > 1e12).
   Counterpoint in the record: CHECKLIST 2026-12-03 entry, failed solves on the gravel fill case 36 vs 9
   (tapered W-P) and 31 vs 8 (Parker 1990) new against old defaults (centered + section TOGETHER).
3. `_width_relaxed = False` + `_width_root` (~55 lines). Record: note-width-relaxation (three roots), CHECKLIST
   98-106, PLAN-simple-models 128-134. Tests: test_evolving_channel::test_width_relaxes_at_the_widening_time
   (whole test is the backward-Euler rate), flag asserts.
4. `_exchange_relaxed = False` (~15 lines + `X` key). Record: analysis-gravel-threshold/DIAGNOSIS.md 330-345
   (rate form overstates by x/(1-exp(-x)), ~2,600 at the failed step); CHECKLIST item 6 still lists it open.
   Tests: test_exchange_relaxed loses one test and one line; the other two keep working.
5. `_face_fit = False` (2 lines). Record: FRAME (gap 0.97 m vs 0.012 m). Test: one bite half.
REMOVE (no test sets them): `_friction_weight` (constant 0.5), `_last_bracket`, `_section_derivatives`,
`_upstream_IDs`, `Rf` key, `_face_ratio = "bounded"` (record: CHECKLIST 764-766, worse; no test), unused
imports in grlp.py and six test files, diffusion local `p`.
KEEP: `_outlet_fit` (flow part; solve_flow and the fixed-channel suite use it), `_supercritical` and its warning
(diagnostic, tested), `_energy_floor`, `_friction_fit`, `_chi_gone`, `_width_relax_parts`, `_face_log_floor`
(numbers; could be class constants), `BackwaterWarning` (live), `_face_depth` (used by `_nucleus`).
ASK:
- `_base_level_section` + the ghost cell in `_faces` (~60 lines, test_base_level_fields outlet half): FRAME
  asks AW "decide whether the face stays in the code" (measured not better on a mobile bed).
- `sediment_partition="rouse"` (`_arriving` sideways rule, its Jacobian, `top`/`lift`/`phi`, closure
  `load_above`/`rouse_number`; test_arrival_rule 5+ tests, test_rouse_profile): AW said "hold, but deprecate"
  (CHECKLIST 245). Cost meanwhile: `load_above` is evaluated in every `_section` call under "capacity".
- `_flow_after_edit = False`: AW asked to keep the simple first guess available (CHECKLIST 405-414); test
  docstring now says that path loses its channels under the new defaults.
- `_face_ratio = "power"`: plain ratios did better than bounded widths for sharp Wong-Parker (642 vs 35 yr),
  "not diagnosed" (CHECKLIST ~771).
- `_face_kappa` other than 0: a scheme number; tests use -1 (Jacobian, conditioning, closed-cell). Fix as a
  constant or make it a constructor argument?
- `channel_blend` (AW: "keep ... available as an option", CHECKLIST 298) and `_floodplain_relief` (PARKED; note
  `_faces` raises NotImplementedError for relief under the default "law" rule, so relief cannot evolve now).
- `StreamPower(U=...)` "kept for compatibility" and the `build_network` re-export: public-API decisions.
- The `res is None` guards in `_newton`/`_march` after `_width_root` goes.

Not examined in depth: plot.py, valley.py, width.py, scheduler.py, model.py, analysis/, closures beyond the Rouse
pieces (only grep for markers and unused names); examples/ and scripts/ (grep only: no private switch set there);
analysis scripts under docs/ that set removed attributes (they become silent no-ops, as FRAME already notes).

Closure-leak check (base copy, pytest test_three_cell_face.py test_face_sections.py in one process): still running after about 20 minutes when stopped, no test summary. Suggests the leaked unit load stalls the face-section runs; NOT verified.

STATUS: COMPLETE
