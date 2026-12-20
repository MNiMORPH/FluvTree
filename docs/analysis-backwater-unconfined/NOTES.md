# Backwater with an unconfined self-formed channel

**Status: COMPLETE**

Branch `feature/backwater-unconfined` (from `main` b1d4be3), worktree
`~/models/FluvTree-backwater-unconfined`.

Goal: let `backwater=True` run with `valley_confined=False` (GRLP gravel, SRLP
sand), which `processes/alluvial.py` refuses today.

## Sources read

- `src/fluvtree/processes/alluvial.py`: the refusal (`raise ValueError("backwater
  needs valley_confined=True")`) and the solver routing in `_on_bind`: rock ->
  `FiniteVolumeSolver` (passes `valley_confined` and `hydraulics`); unconfined
  hydraulic radius -> FV, no hydraulics; unconfined with a Lake -> FV, no
  hydraulics; `width_mode` -> `DiffusionSolver`; confined -> FV with hydraulics;
  otherwise (unconfined, normal flow) -> `DiffusionSolver`, which has no
  hydraulics at all.
- `src/fluvtree/solvers/finite_volume.py`: module docstring; `_width_and_flux`
  (unconfined: the closure's own power law `sediment_discharge`); `_slopes`,
  `_capacity_flux`, `_coupled_system`, `_newton_coupled`,
  `_coupled_rock_system`, `_step_for_transition` (returns at once when not
  `valley_confined`), `_write_width_fields`.
- `src/fluvtree/hydraulics.py`: `GraduallyVariedFlow._section` already takes
  `valley_confined` from the solver: a self-formed section at depth `h` has
  `S_f = friction_slope_self_formed(h) = (h S)/h`, the bank-threshold product
  held, and width `channel_width(Q, S_f)`, passed to `select_channel_width(B,
  b_self, imposed, s.valley_confined)`; with `valley_confined=False` the width is
  `b_self` unlimited. The cell-scale spread of the wall-bound transition
  (`half_range`) is applied only when confined. `step_equations` takes the
  capacity as `sediment_discharge_fixed_width(Q, S_f, b)` and `dQs_dh` by
  forward difference. The module docstring already names the "known error of
  the self-formed width in a backwater" (narrower and deeper the lower the
  friction slope).
- `src/fluvtree/closures/base.py`, `gravel.py`, `sand.py`: `channel_width` (wide:
  `b ~ Q S**(7/6)`), `channel_depth` (`h = C/S`), `friction_slope_self_formed`
  (`C/h`); the hydraulic-radius form changes `channel_depth` into a hydraulic
  radius, so `friction_slope_self_formed(h) = C/h` is then not the inverse of the
  depth.
- `src/fluvtree/width.py`: `select_channel_width` with `valley_confined=False`
  returns the proposal unlimited (an imposed width still wins).
- `docs/DESIGN-general-width.md` Sect. 3, 4, 9: `valley_confined=False` is GRLP
  and SRLP; `B` is never infinity, because it is also the storage width.
- `git log -S"backwater needs valley_confined"`: the refusal came in with
  backwater itself (f166839, 2026-11-26). Its commit message gives no physical
  reason; the refusal follows the routing (unconfined normal flow went to the
  `DiffusionSolver`, which cannot carry depths).
- `tests/test_backwater.py`: helpers `_reach`, `_profile`; the existing
  "self-formed sand" case (valley of 1e6 m) already runs the self-formed section
  under backwater, confined by a valley too wide to reach.

## Baseline (before any change)

`PYTHONPATH=src python -m pytest -q tests/test_backwater.py
tests/test_rock_backwater.py tests/test_lake.py tests/test_alluvial_process.py
--tier all`: `47 passed, 4 warnings in 4.93s`.

`bit_identity.py` (this folder) hashes the bed, depth and rock after five
10-yr steps on six existing paths (confined sand backwater, sand self-formed in a
wide valley with backwater, confined gravel backwater with a normal outlet,
sand rock backwater, sand unconfined normal flow on the DiffusionSolver, gravel
unconfined rock normal flow on the FV). Output before: `bit_identity_before.txt`.

## 1. Why the combination is refused

A backwater section needs a channel width: the step equation needs the flow area
`b h` for the velocity head, and the friction slope comes either from the bank
threshold (self-formed: `S_f = C/h`, `b = channel_width(Q, S_f)`) or from the flow
resistance at a given width (wall-bound or engineered). The unconfined
self-formed channel provides exactly the first: a width law in `(Q, S)` with no
valley limit. So nothing physical is missing; `GraduallyVariedFlow._section`
already evaluates the unconfined case (it reads `solver.valley_confined`).

The refusal is a routing matter. `DiffusionProcess` sends unconfined normal flow
to the `DiffusionSolver` (the GRLP/SRLP Picard solver of the expanded power law),
which has no depth unknowns; backwater lives only in the `FiniteVolumeSolver`'s
coupled bed + depth system. When backwater was added (f166839) the unconfined
case was refused rather than routed to the FV.

## 2. Physics (PROPOSAL for AW, not settled)

The reading: at every node the channel takes its self-formed width at the local
friction slope, `b = channel_width(Q, S_f)`, with no limit from a valley; the
section's friction slope is the one that holds the banks at threshold,
`h S_f = C` (gravel `C = R (1 + eps) tau*_c D`, sand `C = (1 + eps) tau_bank /
(rho g)`); the step-backwater equation uses that `b`; the sediment flux of the
section is the self-formed law at `S_f`. This is what `GraduallyVariedFlow`
computes today for a self-formed section that does not reach its valley walls;
unconfined removes only the cap `min(b_self, B)`.

**Reduction to normal flow.** At normal depth `S_f` equals the bed slope, so the
width, depth and flux are those of the unconfined normal-flow channel at that
slope. The flux at the section is `sediment_discharge_fixed_width(Q, S_f,
b_self)`, which equals the self-formed power law `sediment_discharge(Q, S_f)` to
round-off: largest relative difference `3.997e-15` (gravel) and `2.442e-15`
(sand) over `S` from 1e-6 to 1e-1 (`section_limits.py`). I keep the existing
evaluation rather than branch to `sediment_discharge`, so the confined path is
untouched.

**The lake limit.** In the self-formed section `S_f` is not an independent
variable: `S_f = C/h`, so it goes to zero only as the depth goes to infinity.
At any finite depth the width is finite and positive. `section_limits.py`
(gravel, D = 30 mm, Q = 100 m3/s, S = 0.005; sand, D = 0.5 mm, Q = 12000 m3/s,
S = 1.5e-4), pasted:

```
gravel D=30 mm, Q = 100 m3/s, S = 0.005: h S_f = 0.0029403 m, normal depth 0.5881 m
  h/h_n      S_f        b [m]     b*h [m2]   u [m/s]   Froude   Q_s [m3/s]
        1  5.000e-03      103.7      60.97      1.64   0.6830  8.4745e-03
        2  2.500e-03      46.19      54.32     1.841   0.5421  3.7750e-03
        5  1.000e-03      15.86      46.63     2.145   0.3994  1.2961e-03
       10  5.000e-04      7.064      41.54     2.407   0.3170  5.7736e-04
      100  5.000e-05     0.4813       28.3     3.533   0.1471  3.9335e-05
    10000  5.000e-07   0.002234      13.14     7.612   0.0317  1.8258e-07
sand D=0.5 mm, Q = 12000 m3/s, S = 0.00015: h S_f = 0.000734319 m, normal depth 4.895 m
  h/h_n      S_f        b [m]     b*h [m2]   u [m/s]   Froude   Q_s [m3/s]
        1  1.500e-04       2430  1.189e+04     1.009   0.1456  5.7725e-01
        2  7.500e-05       1082   1.06e+04     1.132   0.1156  3.2397e-01
        5  3.000e-05      371.6       9096     1.319   0.0852  1.5097e-01
       10  1.500e-05      165.5       8104     1.481   0.0676  8.4729e-02
      100  1.500e-06      11.28       5521     2.174   0.0314  1.2436e-02
    10000  1.500e-08    0.05235       2563     4.683   0.0068  2.6794e-04
```

So the law neither diverges nor vanishes at a finite depth: `b ~ h**(-7/6)`, the
flow area `b h ~ h**(-1/6)`, the velocity `u ~ h**(1/6)` (rises slowly), the
Froude number `~ h**(-1/3)` (falls), the flux `~ h**(-p)` (falls to zero
smoothly). The specific energy `h + u**2/2g` rises monotonically with `h`, so the
subcritical branch of the step equation has a unique root. The problem is
well-posed; there is no singularity to regularize, and I add no threshold, cap
or band.

What is wrong is the physics, not the mathematics: a 10-m-deep gravel lake
section carries its 100 m3/s in a channel 7.1 m wide moving 2.4 m/s, faster than
the 1.6 m/s of the river at normal depth. That is the "known error of the
self-formed width in a backwater" that `hydraulics.py` already documents for the
confined case below its walls; unconfined, no valley wall stops it.

**PROPOSAL A (implemented, as the natural reading):** the self-formed width at
`S_f`, unlimited, as above. Results in a deep backwater carry the narrowing.

**PROPOSAL B (not implemented; AW to decide):** in a ponded reach, hold the width
at some floor that is not set by the local friction slope, for example the
self-formed width at the bed slope of the reach upstream of the backwater, or the
width of the section at the start of the step. Either is a threshold or a rule I
would be inventing; named here, not built.

**PROPOSAL C (the cure already planned elsewhere):** a channel width that is a
state (the evolving-channel solver, docs/PLAN-dynamic-width-build.md), so that a
ponded channel keeps the width it had.

**An observation on the critical-depth control (left as it is).** Because the
self-formed section's `u` rises with `h`, its specific energy has no minimum in
`h`: `dE/dh > 1` everywhere, and with `dS_f/dh = -C/h**2 < 0` the step row
`G = z + E - S_f L/2 - (...)` rises with `h` too, so the energy equation has one
root at any depth. The critical-depth control (`_critical_control`, the rule
`h - u**2/g = 0`, Froude one) is the rectangular fixed-width rule; in a
self-formed section Froude one (`~ h**(-1/3)`, so at small depth) is not where
`E` has its minimum. This holds today for the confined self-formed sections
below their walls as well; unconfined changes nothing about it. In the cases
below the Froude number stays well under one (gravel 0.68 at normal depth).

## 3. Implementation

Routing only (`processes/alluvial.py`, commit 97f0ffe): `backwater=True` with
`valley_confined=False` builds `FiniteVolumeSolver(valley_confined=False,
hydraulics=GraduallyVariedFlow(water_level))` (or, with `rock_K`, the rock
branch, which already passed both); Newton tolerance `1e-6` as confined;
`step_control` allowed. Refused with it, each with its own message:
`floodplain=True` (a floodplain of width `B - b` needs a valley), the hydraulic
radius (`friction_slope_self_formed` is the inverse of the depth only in the
wide-channel form), `niter` and `gravel_attrition` (Picard-solver options), and
a gravel closure without `D` (no width or depth). Nothing in `hydraulics.py` or
`finite_volume.py` changes: the self-formed section and its derivatives already
take `valley_confined` from the solver, and the step-size control for the
wall-bound transition returns at once when unconfined.

After it: the four test files `46 passed, 1 failed`, the failure being the test
that asserted the old refusal (updated in the same commit to assert the new
routing and the four refusals); `bit_identity.py` output identical to
`bit_identity_before.txt` (`diff` empty).

### Jacobian against finite differences

`jacobian_check.py`: the analytic Jacobian of `_coupled_system` (and of
`_coupled_rock_system`) against central differences of the residual (step
`1e-6 max(|x|, 1)`), after one 1-yr step on 12-node unconfined reaches with a
bed perturbed by a sine of 0.3 `S dx`, a raised water level at base level, and a
BDF2-like weight `a = 1.5`. Pasted:

```
gravel unconfined          unknowns  24, nodes deeper than twice the head's:  2; largest relative difference 8.147e-07; largest analytic entry where FD is ~0: 0.000e+00
   worst entry row 6 col 17: analytic 1.573681e+01, FD 1.573681e+01, |row max| 1.574e+01
sand unconfined            unknowns  24, nodes deeper than twice the head's:  1; largest relative difference 9.327e-08; largest analytic entry where FD is ~0: 0.000e+00
   worst entry row 21 col 33: analytic -6.435536e-07, FD -6.434853e-07, |row max| 1.000e+00
gravel unconfined + rock   unknowns  36, nodes deeper than twice the head's:  2; largest relative difference 1.062e-04; largest analytic entry where FD is ~0: 3.191e-08
   worst entry row 5 col 16: analytic 3.040338e-04, FD 3.040285e-04, |row max| 1.784e+01
sand unconfined + rock     unknowns  36, nodes deeper than twice the head's:  1; largest relative difference 1.751e-05; largest analytic entry where FD is ~0: 2.866e-12
```

(The "worst entry" line prints before its case's summary line.) Without rock
the largest relative difference is `8.147e-07`, the size of the forward
difference (`1e-7 h`) by which `dQs_dh` and `dG_dh` are taken. With rock the
`1.062e-04` and `1.751e-05` sit on entries 5e4 and 1.6e6 times smaller than
their row's largest (`3.04e-4` against `17.8`; `6.4e-7` against `1.0`), where
the central difference itself carries that much round-off; relative to the row
they are `3e-10` and `7e-11`. The rock path follows at no cost and is included.

## 4. Tests (`tests/test_backwater_unconfined.py`)

The valley (storage) width is set below the self-formed width at the bed slope
(gravel 60 m against 103.7 m; sand 1500 m against 2430 m), so that a width
limited by the valley would show in every test.

Named before writing each (the quantity the code touches / the quantity the test
reads / same object?):

- (i) `test_uniform_reach_with_a_normal_outlet_is_unconfined_normal_flow`
  [gravel, sand]. Touches: the section width, friction slope and capacity in
  `GraduallyVariedFlow.step_equations`, unconfined. Reads: `eq["b"]`,
  `eq["S_f"]`, `eq["Q_s"]` and the depths of the solved profile, against the
  closure's own `channel_width`, `channel_depth` and `sediment_discharge` at the
  bed slope; then the bed and depths after three 10-yr steps against the
  `FiniteVolumeSolver`'s unconfined normal flow (the same solver, not the
  `DiffusionSolver`: same method, or no comparison). Same objects: yes for the
  section values. The bed comparison is weak on its own (a uniform reach at its
  own supply does not move under either), and is kept as the stated reduction.
- (ii) `test_a_raised_water_level_ponds_the_river_and_traps_its_sediment`
  [gravel level 10 m, dt 0.05 yr, 40 nodes; sand level 12 m, dt 1 yr, 80 nodes].
  Touches: the coupled step on the unconfined section. Reads: (1) the stored
  volume `stored_volume()` (cell length x storage) against `dt (supply - out)`
  from `boundary_fluxes()` over one backward-Euler step: an identity of the
  scheme, same objects; (2) the bed change (no erosion, a deposit) and the
  depths (a backwater: outlet deeper than twice normal, head within 5 % of
  normal); (3) every section's width `hydraulics.b` against the self-formed law
  at the friction slope of its depth, `channel_width(Q,
  friction_slope_self_formed(h))`: the same object the step uses.
- (iii) `test_a_y_network_runs_and_conserves_sediment` (gravel, two 50 m3/s
  tributaries into a 100 m3/s trunk, level 10 m): the same budget over a first
  step, then four BDF2 steps with every warning an error; widths as in (ii).
- rock: `test_deep_rock_is_the_unconfined_backwater_run_without_rock`: rock
  200 m under the bed (cover `exp(-400)`): bed and depths after three 1-yr steps
  against the run with no rock. Identity of two paths through the same step
  equations.

Measured (`measure_tests.py`, pasted), and the tolerances set from them:

```
(i) gravel rel h 2.22e-16, S_f 3.33e-16, b 4.44e-16, Q_s 2.22e-16; bed vs normal flow after 3 steps max|dz| 0.00e+00 m; h after 2.22e-16
(i) sand   rel h 3.33e-15, S_f 3.44e-15, b 3.77e-15, Q_s 3.55e-15; bed vs normal flow after 3 steps max|dz| 0.00e+00 m; h after 3.33e-15
(ii) gravel budget rel error 4.82e-13; out/supply 0.050; dz min 0.00e+00 max 0.308 m; h head/h_n 1.0000, outlet/h_n 13.06; width rel 0.00e+00; b head/B 1.73, b outlet/b head 0.050
(ii) sand   budget rel error -2.51e-14; out/supply 0.481; dz min 2.80e-02 max 0.162 m; h head/h_n 1.0213, outlet/h_n 2.40; width rel 0.00e+00; b head/B 1.58, b outlet/b head 0.368
(iii) Y network budget rel error 4.82e-13
(rock) bed change 6.313 m; max|z_a - z_b| 3.26e-12 m; max|h_a - h_b| 3.25e-12 m
```

Tolerances: (i) `rtol 1e-12` on the section values, `1e-12 m` on the bed;
(ii, iii) budget `rel 1e-10`, widths `rtol 1e-12`; rock `1e-9 m`. In the
gravel case (ii) the deepest section (13 normal depths) has a channel 5 % as
wide as the river upstream: the narrowing of PROPOSAL A, measured.

### Shown to bite

- Break: the new routing builds the solver with `valley_confined=True` in place
  of `False` (one word, `processes/alluvial.py`). Result: `6 failed in 1.73s`,
  every new test (widths capped at the valley). Restored by the reverse text
  swap; `git diff --stat src` empty after.
- The budget line in (ii) is an identity of the scheme and does not depend on
  the routing; a step cut to one Newton iteration (`max_iter=1`) fails both
  cases of (ii), on the non-convergence warning (the test turns warnings into
  errors) before the budget is read. Restored; `cmp` against a copy identical.

## 5. Consequences for AW to weigh (with PROPOSAL A)

- **Rock under an unconfined lake is cut.** With backwater the rock is cut at
  the friction slope of its section (`_rock_rate_hydraulic`). A self-formed
  section's `S_f = C/h` falls only as `1/h`, so rock under a lake 10 normal
  depths deep is cut at a tenth of the rate upstream, not at nearly zero as
  under an engineered or wall-bound lake section. `test_rock_backwater.py`
  already avoids this case by giving its lake an engineered width ("a
  self-formed channel narrows in a backwater ... and its friction slope then
  falls only as 1/h"). Unconfined, nothing avoids it.
- **Sediment passes through a lake.** The capacity of a ponded section is the
  self-formed law at `C/h`, so it falls as `h**(-p)` and never to zero: in the
  sand case (ii) 48 % of the supply reached the outlet in the first year under
  a water level 2.4 normal depths deep at the outlet (`out/supply 0.481`).
- Both follow from PROPOSAL A and would change under B or C.

## 6. Not done

- No change to the critical-depth control for self-formed sections (Sect. 2,
  observation).
- A `Lake` (`network.add_lake`) with backwater stays refused, unconfined as
  confined (the solver's existing `NotImplementedError`).

## 7. Final checks

- The four existing files plus the new one, both tiers: `53 passed, 4 warnings
  in 13.64s`; `bit_identity.py` output identical to `bit_identity_before.txt`.
- Default tier, `PYTHONPATH=src python tests/run_tests.py -j 4` (machine load
  about 12 from other sessions), last line:
  `every file (tier default): 1307 passed, 0 failed, 4 skipped or expected to fail, in 249 s (100 files, 105 jobs, 4 workers)`
