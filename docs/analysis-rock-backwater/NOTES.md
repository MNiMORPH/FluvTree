# Rock under the alluvium with backwater: working notes

COMPLETE (see the end; "Critical-depth control" added after f)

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

COMPLETE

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

### b. The control (09a311b)

Each wet section's energy row G becomes min(c, G), c = h - u^2/g (zero at
Fr = u/sqrt(g h) = 1, positive below), G written to rise with depth on the
subcritical branch (the normal-depth outlet row enters as -G). Where the
subcritical root exists it is kept; where G > 0 already at critical depth the
section is at critical depth (a control) and the profile above steps from it.
A supercritical reach is represented by critical depth at each of its sections
(no section is drawn below h_c). The min is rounded over critical_band = 0.01 m
in c - G by the quadratic of evolving_channel._band_min (copied into
hydraulics: evolving_channel imports hydraulics), exact outside the band.
critical_band = None turns it off. check_froude no longer warns with the
control on (no section can exceed Fr = 1 at a root: the rounded min is <= min).
In a compound section the Froude number is that of the mean velocity over the
channel depth (the one written as `froude`).

After: bit_identity.py 4ca5d221daf46f2d, 2901a6e821d43a56, b385430b943b33db
(unchanged); record_gvf.py: 81 of 81 default-tier tests and 3 of 3 long-tier
sobekre tests have the same depth hashes (0 differing).

### c. Tests (tests/test_critical_control.py), measured

- sill, dx 10 m, Q 200, b 50 m (h_c 1.1773098969298441 m): crest h - h_c
  -2.473576898864849e-13 m, Fr - 1 3.1530333899354446e-13; lake energy head
  just above 13.823119847572285 m against crest + 1.5 h_c 13.765964845394766 m
  plus the half-step friction 0.057155002177974285 m (identity error
  -4.565237077258644e-13 m); lake water surface 13.798856108658441 m.
- subcritical (largest Fr < 0.6): depths and bed after 3 steps, array_equal
  with the control and without.
- conservation, sill on rock, dx 50 m, 3 backward-Euler steps, tol 1e-10:
  relative errors 8.326120829830567e-13, -1.0484654922038317e-12,
  -1.2997891947937509e-12; rock cut 0.0048 m per step; Fr at crest 1 to 2e-16.
  Newton converges quadratically to 3e-11 m and stops at the rounding floor
  (8.7e+03, 3.3e+03, 3.7e+02, 3.5e+00, 1.0e-01, 3.3e-04, 3.4e-09, 3.9e-11);
  with the control off it does not converge (residual 4.6e+02 after 50).
- Jacobian of the energy rows at controls (18 near-critical nodes): largest
  row-relative error 3.3313649272061774e-07.

Bites (in a scratch copy of src/ and tests/, restored, cmp identical):
- control off (`if False:`): sill, conservation and Jacobian tests fail
  (profile residual 13.4768 m; coupled Newton 459.171 m after 50 iterates).
- a smooth min not exact outside its band (0.5 (c + G - sqrt((c-G)^2 + eps^2))):
  subcritical bit-identity fails (and the sill depth off by 9.66e-05 m).
- the control's own derivative (wa dc) dropped: singular matrix; sill,
  conservation, Jacobian tests fail.

### d. Default tier

`PYTHONPATH=src python tests/run_tests.py -j 3`:
every file (tier default): 1293 passed, 0 failed, 4 skipped or expected to fail, in 187 s (98 files, 103 jobs, 3 workers)

### e. The inner-lake example with the control (19d2c5b, png)

`PYTHONPATH=src python -W ignore examples/five_rivers/five_rivers_inner_lake.py`
(about 10 s):

```
  10 yr: lake nodes  6; sill 12.00 m; water surface at the sill 13.18 m, just above it 14.33 m; deepest water above the sill 6.35 m; largest change below the sill on river 3 -3.38 m, on river 5 -1.92 m
  25 yr: lake nodes  0; sill 12.06 m; water surface at the sill 13.23 m, just above it 14.30 m; deepest water above the sill 2.03 m; largest change below the sill on river 3 -2.31 m, on river 5 -2.39 m
  50 yr: lake nodes  0; sill 12.07 m; water surface at the sill 13.25 m, just above it 14.31 m; deepest water above the sill 1.95 m; largest change below the sill on river 3 -0.95 m, on river 5 -1.26 m
 100 yr: lake nodes  0; sill 12.66 m; water surface at the sill 14.48 m, just above it 14.76 m; deepest water above the sill 1.95 m; largest change below the sill on river 3 +0.57 m, on river 5 +0.00 m
 200 yr: lake nodes  0; sill 14.05 m; water surface at the sill 15.98 m, just above it 16.20 m; deepest water above the sill 1.93 m; largest change below the sill on river 3 +2.07 m, on river 5 +0.04 m
 400 yr: lake nodes  0; sill 15.66 m; water surface at the sill 17.53 m, just above it 17.78 m; deepest water above the sill 1.86 m; largest change below the sill on river 3 +3.65 m, on river 5 +0.08 m
```

At 10 yr (decomposition, scratch script on the same run): crest 12.0000 +
1.5 h_c = 13.7660 (h_c 1.1773, Fr at the sill 1.000000), plus the half-step
friction 0.5 (S_u + S_c) L = 0.5872 m (L = 250 m, S_c 0.00468 at critical
depth), less the lake's velocity head 0.0203 m = 14.3328 m, the lake level.
The 0.59 m is the standard step's trapezoid putting the crest's critical-depth
friction slope over half a 250-m cell: a discretization error of a sill one
node wide (proposal 2 below). The lake (bed below the crest) is filled by 25 yr
(was: 4 nodes left at 50 yr, none at 100 yr). Hypothesis, untested: with the
water lower, the delta builds lower, nearer the crest.

### f. Standard self-formed closures over the sill (AW, 2026-12-09: "Try the supercritical flow at the lake outlet. I'm not sure how it will work with standard GRLP/SRLP.")

`self_formed_sill.py reach|inner gravel|sand on|off [wall s]`: GravelBed
(D 5 mm) and SandBed (D 0.5 mm, n 0.035, tau_crit_bank 6), self-formed width
(no b_engineered; hydraulic_radius False, as backwater without floodplain
requires), backwater, normal flow at the outlet, rock sill (K = 0). "reach":
the test geometry at dx 50 m in a 1000-m valley, 10 steps of 1 yr, no supply.
"inner": the inner-lake example with b_engineered removed, 20 steps of 2.5 yr.
Wall-time guard 60-90 s per run.

Reach, gravel, control on: runs (10 steps in 0.5 s); crest Fr 1.000 from the
first solve; water at the crest 12.16 m, lake just above 12.39 m, crest +
1.5 h_c 12.24 m (h_c 0.160 m); width at the crest 1000.0 m (the self-formed
width at critical depth exceeds the valley, so the crest is wall-bound),
36.1 m just above (the narrow channel of a backwater, "Known error").
Reach, gravel, off: first solve Fr 1.427 at the crest, lake 12.68 m; the first
1-yr step does not finish in 60 s (it is cut into ever shorter parts by the
wall-bound step control; "Newton did not converge to tol=1e-06 m in 50
iterations"). (A first try without the guard ran 300 s and was ended by its
own `timeout`.)
Reach, sand, on: runs (0.6 s); Fr 0.961 at the first solve, 1.000 at 1-4 yr;
water at the crest 12.16 m, lake 12.70-12.75 m, crest + 1.5 h_c 12.24 m; width
1000.0 m at the crest, 41.5-42.5 m above. From 5 yr the water surface rises
without bound (17.72 m at 5 yr, 58.71 m at 10 yr; widths down to 3 m). Cause,
from the profiles: the bare sand below the sill is stripped (no supply) to the
outlet bed -9.00 m = z_bl, so the normal-flow outlet has a slope near zero and
an unbounded normal depth, and the self-formed width narrows as the depth rises.
Not the control (the crest's Fr is 0.14 then); an artifact of my test reach.
Reach, sand, off: the first step does not finish in 60 s, as for gravel.
Inner, gravel, on/off (1.1 s each): identical to 25 yr (crest Fr 0.943); at
50 yr on: crest Fr 1.000, lake just above 13.30 m; off: Fr 1.135, 13.67 m
(warnings "reaches a Froude number of 1.01 ... 1.09"); crest + 1.5 h_c
12.24 m (h_c 0.160); width at the crest 995.8 / 999.8 m, just above 28.9 /
26.7 m.
Inner, sand, on/off (0.7 s each): crest Fr at 0, 2.5, 25, 50 yr 0.274, 0.626,
0.848, 0.422 (on) and 0.274, 0.626, 0.889, 0.420 (off); the off run warns of
Fr 1.00-1.07 at steps not printed; at 25 yr lake just above 14.27 (on) and 14.48 m (off) against crest +
1.5 h_c 12.25 m; crest buried in sand by 50 yr (12.16 m). Width at the crest
1000.0 m at 25 yr, just above 381.5 / 384.3 m.

So: with the self-formed width the crest goes wall-bound at critical depth
(the critical-depth width exceeds the valley), and the control is well posed
there because the width is the valley's. Where the crest is a control the
lake stands above crest + 1.5 h_c by 0.15 m (gravel reach), 0.51 m (sand
reach, 1-4 yr) and 1.06 m (inner gravel, 50 yr): the half-step friction at
critical depth (proposal 2), here of a 0.16-m-deep sheet over a 1000-m crest,
and the narrow lake channel above it.

### Proposals for AW

**Adopted (AW, 2026-12-09):** "use them", for now: rock incision on the friction slope, the cover scaling
capacity as under normal flow, and critical_band = 0.01 m on by default. Item 2's two options (finer cells at a
sill, or a weir rule) are not built: the half-step friction stays as it is.

1. critical_band = 0.01 m (in c - G, meters of depth margin), on by default.
   Absolute, not relative: for flows a few centimeters deep it would be wide.
2. The lake stands above crest + 1.5 h_c by the standard step's half-step
   friction at critical depth: 0.587 m in the inner-lake example (250-m
   cells). Options: finer cells at a sill; or no friction loss on the step
   into a control (a weir rule: the energy head above = that of the control).
   Not done: it changes the step equations of every reach.
3. Self-formed crests go wall-bound at critical depth (1000 m in a 1000-m
   valley): the control is well posed there only because the valley caps the
   width. In an unconfined valley the self-formed width at critical depth has
   no cap; not tried.
4. The sand test reach shows the normal-flow outlet's unbounded depth once the
   outlet bed reaches z_bl (slope near zero); not the control, but a
   self-formed channel narrows with it: the water rises from 12.75 m at 4 yr
   to 58.71 m at 10 yr.
5. _band_min now exists twice (hydraulics, evolving_channel); moving it to
   one place touches evolving_channel.
6. CompoundChannelFlow takes the control with the Froude number of the mean
   velocity over the channel depth; overbank this is not the compound
   section's critical condition (dE/dh = 0).
