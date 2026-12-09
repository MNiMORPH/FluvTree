# Forcing changed between calls keeps the BDF2 history

COMPLETE

Branch `feature/forcing-history` (worktree `~/models/FluvTree-forcing`), from
`feature/door3` at 30778f1. Python `/home/awickert/anaconda3/bin/python`,
`PYTHONPATH=src`.

## The problem

`LongProfileSolver._restart_where_changed` (src/fluvtree/solvers/base.py) drops the
BDF2 history network-wide before a step when anything it reads from the network has
changed since the last step: the reach read (Q, B, head Q_s_0 / S0), x_bl, z_bl,
water_surface_bl, the static source; and (FiniteVolumeSolver with rock) uplift,
rock K and the rock law's discharge. A coupler that sets base level, discharge or
a source every step through the BMI therefore gets backward Euler every step.

## The decisive run, before the change

`order.py` (this folder): a sand reach on the FiniteVolumeSolver, one forcing
varying smoothly, set on the network before every `evolve(nt=1, dt)` at its value
at the step's end. Pre-change code is a `git archive 30778f1 src` copy in the
scratchpad.

    PYTHONPATH=<scratchpad>/before/src python order.py > order_before.out

Result (`order_before.out`): first order for every forcing (ratio 2.0 per
halving); the coupler's base level differs from `evolve(base_level=f)` by 1.4e-2
m at T/80.

    base level: largest change of z over T 1.853 m; |z_ref(T/1280) - z_ref(T/2560)| 4.39e-04 m
      dt = T/10   error 1.1127e-01 m  |coupler - base_level=f| 8.8e-02 m
      dt = T/20   error 5.5709e-02 m  ratio 2.00  order 1.00  |coupler - base_level=f| 5.0e-02 m
      dt = T/40   error 2.7671e-02 m  ratio 2.01  order 1.01  |coupler - base_level=f| 2.7e-02 m
      dt = T/80   error 1.3616e-02 m  ratio 2.03  order 1.02  |coupler - base_level=f| 1.4e-02 m
    discharge: largest change of z over T 0.424 m; |z_ref(T/1280) - z_ref(T/2560)| 2.38e-04 m
      dt = T/10   error 6.1933e-02 m
      dt = T/20   error 3.1327e-02 m  ratio 1.98  order 0.98
      dt = T/40   error 1.5259e-02 m  ratio 2.05  order 1.04
      dt = T/80   error 7.4346e-03 m  ratio 2.05  order 1.04
    source: largest change of z over T 0.139 m; |z_ref(T/1280) - z_ref(T/2560)| 9.52e-05 m
      dt = T/10   error 2.5082e-02 m
      dt = T/20   error 1.2312e-02 m  ratio 2.04  order 1.03
      dt = T/40   error 6.0551e-03 m  ratio 2.03  order 1.02
      dt = T/80   error 2.9653e-03 m  ratio 2.04  order 1.03
    all: largest change of z over T 1.865 m; |z_ref(T/1280) - z_ref(T/2560)| 4.42e-04 m
      dt = T/10   error 1.0907e-01 m
      dt = T/20   error 5.6294e-02 m  ratio 1.94  order 0.95
      dt = T/40   error 2.7463e-02 m  ratio 2.05  order 1.04
      dt = T/80   error 1.3607e-02 m  ratio 2.02  order 1.01

(The before reference is itself first order: its spread between T/1280 and T/2560,
at most 4.4e-4 m, is 3 % of the smallest error in the table.)

Two earlier versions of the reach were discarded before this one: with a head
slope S0 equal to the bed slope the discharge does not move the bed at all, and
over T = 2000 yr (40 diffusive times) the reach is quasi-static and the
discharge's error is at rounding.

## The change (commits 8c07834, 0cff990)

`_restart_where_changed(Z, coefficients=None)` now compares only: base level in
`x`; whether each node carries water (`Q != 0`); the `coefficients` (with rock,
K per node); and, as before, whether the bed is the one last written (and, with
rock, the rock). The `base_level=f` path no longer patches `_read_at_step`.

### Classification (a proposal for AW)

Forcing (kept history; read at the call, held over it = the forcing at each
step's end):
- discharge `Q` (values), valley width `B` (the stored volume of every history
  level is recomputed under the geometry now read, so z is continuous through a
  change of B, as it was through a restart),
- a head's supply `Q_s_0` or slope `S0`,
- base level `z_bl`, the water surface at base level `water_surface_bl`,
- the source (`source` field and `source_rate`),
- with rock: `uplift` and the rock law's discharge (`Q` or another field).

Change of the problem (restart):
- the bed not the one last written (another process changed it); with rock, the
  rock not the one last written (unchanged code),
- base level moved in `x` (the outlet cell changes length: the grid),
- a node gaining or losing all its water (`Q == 0` <-> `Q != 0`): which faces
  carry sediment, like a topology change; without this the switched-off
  tributary moves 0.18 m a step by its history (test bites),
- with rock, a change of K (kept, reasoning below).
- topology / segments / x: fixed at construction; a solver cannot see a change.
- the step ratio > 1 + sqrt(2): unchanged (engine).

Faces rebuilt on a change of Q, B or the heads (`_take_reach` -> `_build_faces`)
touch no history: the history is the bed alone.

Not read as a change at all (pre-existing, unchanged): the imposed channel width
field (`b_engineered`) is read only when the faces are rebuilt.

### Rock K

A K changes where a node's rock meets another unit: a jump in the rate of
incision, a kink in z(t). BDF2's three levels straddle a kink and take the rate
wrong by a fraction of the jump (for z piecewise linear, (3 s2 - s1)/2 in place
of s2 at equal steps), an O(dt) error left once at every kink; a backward-Euler
step from the kink has no such error. Smooth forcing is the opposite case. This
agrees with e74e701 (network-wide restart more accurate than node-local at the
Whitewater contacts). Decision: rock K still restarts BDF2, network-wide, as
before. Not measured here against "no restart at K".

### Jumps in a forcing (measured: rock_and_jump.py (b))

A forcing that jumps is now taken as if smooth. Sand reach, source switched on
at T/2 (a step boundary at every dt):

    before (restart at the jump)            after (history kept)
    dt = T/10   error 5.5159e-03 m          3.5498e-02 m
    dt = T/20   error 1.2403e-03 m  4.45    1.5990e-02 m  2.22
    dt = T/40   error 2.9629e-04 m  4.19    7.5687e-03 m  2.11
    dt = T/80   error 7.2809e-05 m  4.07    3.6464e-03 m  2.08

So a coupler that makes a step change pays first order once. A discharge cut to
1e-9 of itself (not to zero) keeps the history and the tributary moves by it:
0.26 m from the run at zero discharge (FV 0.2645 m, diffusion 0.2609 m); that
test is now a strict xfail. Proposal for AW: a public way for a coupler to mark
a discontinuity (e.g. `solver.restart_history()`, as CVODE's reinit), or no
change; not added.

## After the change

`order_after.out` (FiniteVolumeSolver):

    base level: largest change of z over T 1.853 m; |z_ref(T/1280) - z_ref(T/2560)| 3.67e-06 m
      dt = T/10   error 6.9564e-02 m  |coupler - base_level=f| 0.0e+00 m
      dt = T/20   error 1.9657e-02 m  ratio 3.54  order 1.82  |coupler - base_level=f| 0.0e+00 m
      dt = T/40   error 5.0056e-03 m  ratio 3.93  order 1.97  |coupler - base_level=f| 0.0e+00 m
      dt = T/80   error 1.2513e-03 m  ratio 4.00  order 2.00  |coupler - base_level=f| 0.0e+00 m
    discharge: largest change of z over T 0.425 m; |z_ref(T/1280) - z_ref(T/2560)| 2.84e-06 m
      dt = T/10   error 5.4963e-02 m
      dt = T/20   error 1.5190e-02 m  ratio 3.62  order 1.86
      dt = T/40   error 3.8988e-03 m  ratio 3.90  order 1.96
      dt = T/80   error 9.7603e-04 m  ratio 3.99  order 2.00
    source: largest change of z over T 0.139 m; |z_ref(T/1280) - z_ref(T/2560)| 1.39e-06 m
      dt = T/10   error 2.9242e-02 m
      dt = T/20   error 7.8532e-03 m  ratio 3.72  order 1.90
      dt = T/40   error 1.9613e-03 m  ratio 4.00  order 2.00
      dt = T/80   error 4.8462e-04 m  ratio 4.05  order 2.02
    all: largest change of z over T 1.865 m; |z_ref(T/1280) - z_ref(T/2560)| 5.91e-06 m
      dt = T/10   error 1.1333e-01 m
      dt = T/20   error 3.1810e-02 m  ratio 3.56  order 1.83
      dt = T/40   error 7.8509e-03 m  ratio 4.05  order 2.02
      dt = T/80   error 1.9595e-03 m  ratio 4.01  order 2.00

DiffusionSolver (`python order.py diffusion`; `order_diffusion_before.out`,
`order_diffusion_after.out`): before, ratios 1.98-2.05 at every halving; after,
T/40 -> T/80 ratios 4.01 (base level), 3.99 (discharge), 4.05 (source), 3.85
(all).

Rock (`rock_and_jump.py` (a); bare-rock reach of area_and_base_level.py, z_bl
and a sinusoidal uplift set between calls; reference T/1600):

    before: T/25 5.0859e-01 m; T/50 2.5262e-01 m (2.01); T/100 1.2280e-01 m (2.06)
            |coupler - base_level=f| (uplift held) 5.3e-01, 2.7e-01, 1.4e-01 m
    after:  T/25 2.3326e-01 m; T/50 5.9398e-02 m (3.93); T/100 1.4879e-02 m (3.99)
            |coupler - base_level=f| (uplift held) 0.0e+00 m at every dt

## Coupler semantics

A value set before a call is the forcing at the end of each step of that call
(held over its steps). For second order a coupler sets the value at t + dt
before a call of one step; for base level that is `evolve(base_level=f)` to the
bit. bmi.py not edited (another agent's file); suggested doc note for it: "a
value set with set_value before update() is the forcing at the end of that
step (held over it); set the value at t + dt".

## Tests

- tests/test_forcing_order.py (new, 7 tests, ~5 s): order ratio > 3 at T/20 ->
  T/40 (reference T/320) for base level, discharge, source on both solvers
  (measured 3.94-4.06), and z_bl between calls == base_level=f to the bit.
  Bite: all 7 fail on 30778f1 (ratios 2.14-2.18; FV coupler vs f 8.8e-2 m).
  The threshold 3 is a proposal (between 2 and 4).
- tests/test_discharge_each_step.py: the restart identity now over
  `_bed_lowered`, `_base_level_moved` (new; the twin also copies x_bl),
  `_dried` (new); a new test that `_inflow`, `_base_level_lowered`,
  `_source_added` keep the history; the switched-off tributary split into "does
  not move at none" (passes, bites without the wet rule: 0.18 m) and "1e-9 equals
  none" (strict xfail, 0.26 m).
- tests/test_common_source.py: `..._restarts_the_history` became
  `test_a_source_changed_between_steps_keeps_the_history`.
- The wet-rule bite: with base.py of 8c07834, 6 tests fail (both switched-off
  tests, `_dried` on both solvers).

## Hashed runs (docs/analysis-shared-engine/hash_runs.py)

All 18 unchanged, `all d968c45b78af...` before (30778f1) and after
(`hash_runs_before.out`, `hash_runs_after.out`): no hashed case changes a
forcing between calls (`fv rock, base_level` uses base_level=f).

## Test tiers (after 0cff990, cb7a25b)

    tests/run_tests.py -j 2: every file (tier default): 1240 passed, 0 failed, 3 skipped or expected to fail, in 388 s
    tests/run_tests.py long -j 2: long (tier long): 43 passed, 0 failed, 0 skipped or expected to fail, in 692 s

Not changed (historical working notes): docs/FRAME.md lines 358 and 966 still
say a changed source restarts BDF2; the CHANGELOG entry at line ~389 under
[0.1.0] is released history.
