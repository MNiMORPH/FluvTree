STATUS: COMPLETE (merge c0d21a7; numpy face assembly e409da9; removal of the loop awaits AW)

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

Merge commit: c0d21a7.

## (B) Face assembly with numpy (handoff 3.1), commit e409da9

`_assemble_faces` now builds the system with numpy: `np.add.at` adds each node's diagonal and right-hand-side terms
in the loop's order (faces in order, and the loop's order within a face), and the triplets are listed in the loop's
order. The loop stays private as `_assemble_faces_loop`; shared parts are `_face_terms` and `_face_system`.

Identity, measured: `tests/test_face_assembly_vectorized.py`, 48 cases (valley/capped x no floor/taper/active set
with bypass x S0/Q_s_0 heads x live/switched-off tributary x Euler/BDF2 weights, confluence with an uneven valley,
z_bl = -0.7): CSR arrays, RHS and `_floor_info` equal bit for bit. End to end: `width_hash.py` gives the same 12
hashes as feature/valley-wall-width; `time_faces.py` gives the same z (sha256 16029d200ce89e39) from both assemblies.

Bite (each mutation applied, run, file restored and compared with `cmp`):
- wrong triplet row (`[d, u, d]` -> `[u, u, d]`): 16 failed, 32 passed (the taper cases);
- two diagonal terms of a face added in the other order: 16 failed (the identity is strict at round-off);
- outlet Dirichlet term dropped: 48 passed with z_bl = 0 (the term adds zero there), 48 failed after z_bl = -0.7;
- bypass flux into the next node dropped: 16 failed (the active-set cases).

Speed, measured on the Minnesota-Mississippi + St. Croix + Moose Lake-Kettle network (MississippiTerraces
`paleoflow/moose_lake_outlet/network_outlets_net.json`, 1,917 nodes, 5 segments), capped, taper H = 1 m, S0 = 1e-4,
tol 1e-5, on a shared machine (load average about 12):
- `time_faces.py ... 40`: loop 7.41 s wall, 446 assemblies, 14.50 ms each; numpy 1.77 s, 1.75 ms each; z identical.
- `prof_faces.py`: _face_terms 0.45 ms, numpy assembly 1.46 ms, loop 15.18 ms, spsolve 1.85 ms per call.
Interpretation (hypothesis): the assembly is now about 8x faster and no longer the largest part of a step; spsolve
and the shared flux-law terms are. A whole run gains about 4x, short of the handoff's 10-50x for the assembly alone.

PROPOSAL (AW to decide): delete `_assemble_faces_loop` and make the test compare against a stored reference
system instead, or keep the loop as the test's reference. Kept for now.
