STATUS: IN PROGRESS (merge committed; vectorization of the face assembly next)

# Valley-wall merge notes

Worktree: ~/models/FluvTree-valley-merge, branch feature/valley-wall-merge (from feature/dynamic-width cf6789e), merging
feature/valley-wall-width (534a4f0). Merge base ad1936d.

## (A) The merge: how each conflict was resolved

- `closures/sand.py`: ours. Our side already carries the same fixed-width Engelund-Hansen law (1136a59, credited to
  382c687), plus the hydraulic-radius form and `friction_slope_fixed_width`; theirs is a subset.
- `closures/base.py`: ours, plus their `sediment_discharge_capped` and `effective_channel_width` appended.
- `tests/test_closures.py`: both. Their `test_gravel_has_no_fixed_width_law_yet` dropped: our gravel closure has a
  fixed-width law (beafa4c); `test_base_class_has_no_fixed_width_law` keeps the refusal.
- `tests/test_valley_width_modes.py` (theirs, no conflict, edited for the same reason):
  `test_gravel_closure_refuses_a_width_mode` became `test_a_closure_with_no_fixed_width_law_refuses_a_width_mode`
  (the base closure is refused; gravel is accepted).
  PROPOSAL (AW to decide): let gravel run the width modes on its Wickert-Schildgen fixed-width law; not yet
  exercised beyond construction.
- `solvers/diffusion.py`: our `LongProfileSolver` base (reach read before every step, per-head supply, restart of
  BDF2 after outside changes, named sources) plus their `width_mode`, `floor_scale`, face-flux assembly, active-set
  floor, taper, adverse-slope cut-off. Adaptations of theirs to our base:
  - faces are rebuilt in `_from_reach` (whenever discharge, valley width or a head changes) and when base level moves
    in x, not once at construction;
  - head faces take the head's own `Q_s_0` (falling back to the network one), else the face flux law at the head's
    `S0`: per-head supply now works in the width modes (handoff 3.3);
  - PROPOSAL: `supply_from_slope` in a width mode converts with the head face's own flux law (fixed-width or capped),
    not the power law, so a slope written as a supply gives the same boundary.
- `processes/alluvial.py`: ours plus `width_mode` on `DiffusionProcess` and `SandBed`. PROPOSAL: a width mode routes
  to the DiffusionSolver's face assembly in place of the FiniteVolumeSolver, needs `valley_confined=True`, refuses
  backwater/floodplain, and keeps their Picard defaults (tol 1e-4, niter allowed); `SandBed` then defaults
  `hydraulic_radius=False` (the depth, as built and tested on their branch).
- No entries in `tests/width_modes.json`: their tests build no EvolvingChannelSolver (conftest: such tests are not
  listed and run under either width). Added a `valley-walls` subset to `tests/run_tests.py`.

Open design overlap for AW: our FiniteVolumeSolver already caps the self-formed width at the valley walls
(`valley_confined=True`); their DiffusionSolver `width_mode="capped"` does the same on the GRLP-style solver. Two
implementations of one physics now coexist.

## Checks

- Their four test files: 53 passed (`pytest -q tests/test_valley_width_modes.py tests/test_network_width_modes.py
  tests/test_bedrock_floor.py tests/test_closures.py`).
- Defaults bit-identical to feature/dynamic-width cf6789e (`default_hash.py` here, run once with `src` of an
  archive of cf6789e and once with this tree; sha256 of z, first 16 hex): diffusion default sand 0f74c4a2c9403278,
  gravel d5995bd46e4ecee8, SandBed default (FiniteVolumeSolver) 47270b77a5763b18, evolving channel (sand river,
  10 yr) fba9a3a23591b614: identical on both trees.
- Width modes bit-identical to feature/valley-wall-width 534a4f0 (`width_hash.py`): 12 runs (valley/capped x no
  floor/active set/taper H = 2 m x S0 heads/network Q_s_0) on a confluence network, all hashes identical.
- Full suite after the merge: `python tests/run_tests.py -j 4`: "all: 760 passed, 0 failed, 0 skipped or expected to
  fail, in 536 s (69 files, 116 jobs, 4 workers)".
