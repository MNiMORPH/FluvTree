# Rock under the alluvium with backwater: working notes

COMPLETE through f; "Critical-depth control" (at the end) IN PROGRESS

Branch feature/rock-backwater (worktree ~/models/FluvTree-rockbw), from main
a07e2a9, with main's 13249f5 (the inner-lake example) merged in (fast-forward).

## a. Bit-identity references (before any change, at 13249f5)

`PYTHONPATH=src python docs/analysis-rock-backwater/bit_identity.py`:

```
neither       4ca5d221daf46f2d
rock normal   2901a6e821d43a56
backwater     b385430b943b33db
```

The rock-normal run moves the bed (max |dz| 0.11941266291490571 m) and leaves
thinnest alluvium 0.05408626523683857 m, so it exercises the cover and incision.

## b. The combined system (z, z_r, h) and its Jacobian

Decision (proposal 1 for AW): the rock is cut at the friction slope of the
node's own section, E = K Q**m S_f exp(-h_a/H). S_f >= 0 always (it comes from
the flow resistance), so the positive part is S_f itself; the normal-flow
rounding band (rock_slope_band) is not applied, because applied to S_f it would
put a floor of eps/4 on the slope under a lake, i.e. spurious incision there.
Proposal 2: cover g multiplies the section's capacity flux as under normal flow.

`hydraulics.step_equations` now also returns `dSf_dh` (additive; hashes
unchanged after it).

Jacobian against central differences (tests/test_rock_backwater.py,
engineered width, mixed cover, backwater h from 0.894 m at the head to 9.000 m
at the outlet): largest row-relative error 3.262168992798035e-07.
Bites: dSf_dh term zeroed -> 0.17082191557105142 (fails); cover-by-z term
zeroed -> 1.0 (fails); restored -> 3.262168992798035e-07.

Left out of the Jacobian, as in the coupled system without rock: dB/dz of the
valley width, and the half-range spread of the wall-bound transition.

## c. Wiring and the refusals lifted (7bcb0da)

evolve: start profile over the bed part of (z, z_r); the step is
`_newton_coupled_rock`; under BDF2 it is wrapped in `euler_where_below` (rows
with h_a < 0 stepped as backward Euler), as the normal-flow rock path does.
`_step_for_transition` builds its trial solve from the combined system when
there is rock. `_read_rock` no longer refuses hydraulics; SandBed/GravelBed no
longer refuse backwater with rock_K and pass the hydraulics to the rock solver.
Bit-identity hashes after: unchanged (4ca5d221daf46f2d, 2901a6e821d43a56,
b385430b943b33db).

Seen, not mine: "invalid value encountered in power" in
sand.sediment_discharge_fixed_width, raised inside hyd.solve's damped trial
depths; it occurs identically on the backwater-only path.

## d. Tests (tests/test_rock_backwater.py), measured values

- conservation, 4 backward-Euler steps, tol 1e-11 (a test tolerance), source
  2e-3 m/yr: relative errors [3.104408582051595e-16, -1.940255363782247e-17,
  -7.275957614183426e-17, 7.130438461899757e-16]; rock cut per step 0.0400 m.
- bound, cover 0.05 m, no supply, 6 BDF2 steps: thinnest alluvium per step
  0.000244, 1.19e-06, 5.84e-09, 2.85e-11, 1.42e-13, 0.0; 20 of 20 nodes
  stripped.
- deep lake (water 25 m at outlet, engineered width): largest rock cut under
  water deeper than 10 m 8.306716841666173e-05 m (15 nodes) against at least
  0.2592061861049082 m at the five head nodes (depth 0.895 m): ratio 3.2e-4.
  DEAD END first: with the self-formed width (no engineered width) the lake
  nodes deeper than 5 m were cut 0.0136-0.0329 m against 0.135-0.26 m: the
  self-formed channel narrows in a backwater (hydraulics docstring, "Known
  error") so S_f falls only as 1/h there. That error now reaches rock
  incision under a lake: a point for AW.
- deep rock (200 m, K = 1e-8): bed max diff vs backwater-only
  1.3697487588615331e-11 m, depth 1.3795631303992195e-11 m, over a run that
  moves the bed 19.97 m.
- inner lake (sand, dx 500 m, lake nodes 25-29 4 m deep, sill 30, five steps
  of 0.1 yr): backwater: smallest bed change from head to mouth +0.00565 m,
  mouth +0.769 m, first lake node +2.410 m, last three lake nodes max |dz|
  0.0147 m. Normal flow, same case: mouth -0.192 m.

## d. Bites (each in a copy of src/ and tests/, restored after; copy diffed
identical to the worktree afterwards)

- conservation, alluvium row without -V(z_r): relative errors
  [0.018938408498650767, 0.018866391316544866, 0.018672479626002197,
  0.018535539922530007] -> fails.
- bound, Euler fallback under BDF2 removed: thinnest alluvium
  -0.005360819344623291 m -> fails.
  DEAD END: the first bound bite (cover g dropped from the face flux) did not
  fail cleanly; it ran for minutes (alluvium driven below the rock, steps
  halved to their limit and then marched at that length). Left running, not
  stopped; the bite loop's shell was stopped so no other bite would rewrite
  the source, and the source restored from HEAD.
- deep lake, incision at the bed slope to the receiver instead of S_f: lake
  cut 0.2598076211374174 m vs head 0.25980693775189323 m -> fails.
- deep rock, normal-flow face flux in place of the section's capacity: bed
  diff 6.059354465314532 m -> fails.
- inner lake, same bite: smallest change head to mouth -0.3310728052001739 m
  -> fails.

## e. Default tier

`PYTHONPATH=src python tests/run_tests.py -j 3`:
every file (tier default): 1289 passed, 0 failed, 4 skipped or expected to fail, in 185 s (97 files, 102 jobs, 3 workers)

## f. The inner-lake example on backwater (af2c84f)

`PYTHONPATH=src python -W ignore examples/five_rivers/five_rivers_inner_lake.py`
(10.7 s wall):

```
sill on river 3 at 18.0 km, crest 12.00 m (rock, K = 0)
  10 yr: lake nodes  9; sill 12.00 m; water surface at the sill 12.76 m, just above it 16.73 m; deepest water above the sill 8.74 m; largest change below the sill on river 3 -3.38 m, on river 5 -1.92 m
  25 yr: lake nodes  7; sill 12.00 m; water surface at the sill 12.67 m, just above it 18.42 m; deepest water above the sill 10.43 m; largest change below the sill on river 3 -4.59 m, on river 5 -2.80 m
  50 yr: lake nodes  4; sill 12.00 m; water surface at the sill 12.64 m, just above it 19.07 m; deepest water above the sill 11.08 m; largest change below the sill on river 3 -5.17 m, on river 5 -3.08 m
 100 yr: lake nodes  0; sill 12.83 m; water surface at the sill 14.61 m, just above it 14.91 m; deepest water above the sill 1.86 m; largest change below the sill on river 3 +0.74 m, on river 5 -0.06 m
 200 yr: lake nodes  0; sill 14.29 m; water surface at the sill 16.18 m, just above it 16.42 m; deepest water above the sill 1.90 m; largest change below the sill on river 3 +2.30 m, on river 5 +0.04 m
 400 yr: lake nodes  0; sill 15.85 m; water surface at the sill 17.70 m, just above it 17.96 m; deepest water above the sill 1.85 m; largest change below the sill on river 3 +3.80 m, on river 5 +0.08 m
```

FINDING (open, for AW): once the reach below the sill cuts down, the flow
over the sill crest is supercritical (river 3 node 32, Froude 1.23 after the
first step, 2.27 after the eighth), which GraduallyVariedFlow does not treat
(it warns). The subcritical step then puts a large friction loss on the face
above the sill, and the lake stands 4-7 m above the crest (16.73-19.07 m
against a crest at 12.00 m). A critical-depth control at the crest would hold
it near crest + 1.5 h_c = 13.766 m (h_c = 1.177 m for q = 200/50 m^2/s). The
delta, the starved incision below the sill (-5.17 m at 50 yr) and the fill by
100 yr are there, but the lake level, and so where the delta builds, is too
high while the lake lasts. Proposal: a critical-depth (energy-floor) control
in GraduallyVariedFlow where the subcritical profile has no solution, as the
evolving-channel solver has; not done here (it changes the hydraulics of
every backwater run that reaches Fr = 1).

Figure: water filled between bed and computed water surface everywhere (a
first try filled only where depth > normal depth; that missed the flat lake,
where normal depth is undefined, and painted hairlines along graded reaches).

COMPLETE

## Critical-depth control

IN PROGRESS

### a. References (before any change, at 7d185c6)

Environment: /home/awickert/anaconda3/bin/python (numpy 2.4.6, scipy 1.16.3).
/usr/bin/python (numpy 1.26.4) gives other hashes (3fb70d3a80024228,
7b34d75e9aa4fc8d, 37132b3fab4f52ce): a different environment, not a change.

`bit_identity.py`: 4ca5d221daf46f2d, 2901a6e821d43a56, b385430b943b33db (as in a.).

`record_gvf.py` (sha256 of every depth profile GraduallyVariedFlow solves or
stores, per test, and the largest Froude number) over the eight test files
that use it, default tier: 81 passed, 47 tests call it; largest Froude 0.767
(test_backwater::test_uniform_reach_with_a_normal_outlet_is_normal_flow
[closure2-100.0-0.005-60.0]), then 0.619 (inner lake), 0.587 (deep lake).
Long tier (test_golden_sobekre, 3 tests, 3000 profiles each): largest 0.176.
No test reaches Fr = 1, so every one should stay bit-identical.
References kept in the scratchpad (ref_before.json, ref_before_long.json).
