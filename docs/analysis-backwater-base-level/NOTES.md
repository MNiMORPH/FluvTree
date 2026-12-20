STATUS: COMPLETE

# Base level in time together with backwater (`base_level` with `hydraulics`)

Branch `feature/backwater-base-level`, worktree `~/models/FluvTree-backwater-base-level`,
from `main` at b1d4be3. Python: `/home/awickert/anaconda3/bin/python`, `PYTHONPATH=src`,
`OMP_NUM_THREADS=1`.

## 1. Why the combination was refused

Read from the code at b1d4be3 (`src/fluvtree/solvers/finite_volume.py`,
`src/fluvtree/hydraulics.py`); nothing here is from memory.

**What `base_level` changes each step.** `evolve(base_level=f)` sets, in `take(sub)`,
`self.z_bl = float(f(t + sub))`: the bed elevation at base level at the step's end, on
the solver. It is written to the network (`network.set_z_bl`) once, after the last step
of the call. It moves nothing else: not `x_bl` (a move in `x` is read from the network
by `_read_base_level` at the start of a call, and restarts BDF2), and not the water
surface at base level.

**What the hydraulics' downstream boundary reads.** `GraduallyVariedFlow._outlet_boundary`
reads two things at every evaluation of the step equations:

1. `s.z_bl`, the solver's attribute (through `_flow_bed_at_base_level`; the
   `CompoundChannelFlow` takes its bank height off it). So a `z_bl` moved by
   `base_level` already reaches the flow within the step.
2. `self.water_level`, a property that reads the network's node field
   `water_surface_bl` of the outlet node: an **absolute elevation** [m], or the
   string `"normal"`. With an elevation, the depth at base level is
   `water_level - z_bl`, and the boundary refuses (`ValueError`) where that is
   not positive.

**So the refusal was a missing decision, not a missing mechanism.** With
`water_level="normal"` the combination works with the `raise` taken out and nothing
else: the outlet row is `S_f L = z_out - z_bl`, and `z_bl` is the moved one. With an
elevation, nothing moves the water surface when the bed at base level moves, so a
falling base level would only deepen the water over a hole at the outlet (the river
above feels the water surface, not the bed under it), and a rising one would lift the
bed through the water surface and stop the run. What the water surface does when base
level moves had not been decided.

## Sources read (so a restart can skip them)

- `src/fluvtree/solvers/finite_volume.py` (whole file)
- `src/fluvtree/hydraulics.py` lines 120-450 (`GraduallyVariedFlow`), 585-671
  (`CompoundChannelFlow` outlet)
- `src/fluvtree/solvers/base.py` (`_read_base_level`, `_restart_where_changed`)
- `src/fluvtree/solvers/engine.py` (`march`, `euler_where_below`): not changed
- `src/fluvtree/processes/alluvial.py` (`DiffusionProcess` arguments and `step`)
- `src/fluvtree/network.py` (`set_z_bl`, `set_water_surface_bl`, `set_normal_flow_bl`)
- `tests/test_backwater.py`, `tests/test_rock_backwater.py`, `tests/test_forcing_order.py`

## 2. What was built

`FiniteVolumeSolver.evolve(base_level=f, water_level=g)` with `hydraulics`, on both
coupled paths (bed + depth; bed + rock + depth), and the processes' `base_level` and
callable `water_level` with `backwater=True`. The `NotImplementedError` is gone.

The whole mechanism is one function in `evolve`, `force(sub)`, called before every
attempt of a step (and before the trial solve that chooses a step's length, so that
the trial sees the same boundary as the step):

    z_bl               = base_level(t + sub)                 # as under normal flow
    water_surface_bl   = water_level(t + sub)                # where water_level is given
                       = level_0 + (z_bl - z_bl_0)           # else, where it is an elevation
                       = "normal"  (untouched)               # else

`level_0` and `z_bl_0` are the water surface and the bed at base level as the network
carries them at the call. Nothing in the coupled systems, their Jacobians or the
engine changed: the boundary already read `s.z_bl` and `water_surface_bl` at every
evaluation (section 1). `src/fluvtree/solvers/engine.py` is untouched.

The water surface is written to the network's `water_surface_bl` inside the step
(the flow reads it from there); `z_bl` is written after the last step, as before.

## 3. Proposals for AW (none of these is settled)

**P1. With `base_level` and a water surface given as an elevation, the depth of water
at base level is held: the water surface moves by what `z_bl` moves.** This is reading
(a) of the brief. `water_level` is an absolute elevation today (`water_surface_bl`),
and it stays one: where base level does not move, nothing changes, to the bit. The
alternatives and what each would do:

- *The elevation is held and the bed at base level moves under it.* The river above
  feels the water surface, not the bed below it, so a falling `base_level` would have
  almost no effect on the profile (a deepening hole under a fixed lake), and a rising
  one stops the run with "the water level at base level is not above the bed there"
  once it passes the level. `base_level` would not do what its name says. This is
  still available: `water_level=lambda t: 3.0` holds the elevation.
- *Refuse the combination unless `water_level` is "normal" or a function of time.*
  The strictest reading: nothing is assumed, and the user must say what the water
  does. It costs every user of a fixed lake one more argument.

**P2. The level is moved as `level_0 + (z_bl - z_bl_0)`, not `z_bl + (level_0 -
z_bl_0)`.** The first leaves the level exactly where it was when `z_bl` has not
moved, so a constant history is no history to the bit; the second is off by one
rounding (3.1000000000000005 against 3.1 in the test). Both hold the depth to rounding.

**P3. `water_level` in time is an elevation, independent of `base_level`** (reading
(c)): alone it is a lake rising over a fixed bed; with `base_level` each follows its
own history, and P1's rule does not act. Given where the network says "normal", it
replaces "normal" with the elevation, and the network keeps the elevation after the
call. The alternative, a depth over the moving bed, is `lambda t: base_level(t) + d(t)`.

**P4. The processes take a callable `water_level`** in the same argument as the
number or "normal" (no new argument). At binding the network gets its value at the
network's time. The alternative is a separate argument (`water_level_history`), which
would keep `water_level` a plain value.

**P5. Tolerances in the new tests** (each measured by `measure.py`, output in
`measure.out`):
- `1e-3 m`: the bed under backwater with a normal outlet against normal flow, after
  a fall of 0.1 m in 1000 yr (measured 4.3168e-04 m; about twice that).
- `1e-10 m`, at `tol = 1e-10`: `z_bl` set between calls against `base_level` in the
  call (measured 1.421e-14 m, with rock 5.329e-15 m).
- `1e-8 m`: the depths written against a fresh solve of the flow (measured 0; the
  flow's own tolerance is 1e-10 m of energy head).

No threshold, band, filter or default was added to the solver.

## 4. Tests (`tests/test_backwater_base_level.py`, 17 tests, 0.7 s)

For each: (1) the quantity the code touches, (2) the quantity the test reads, (3)
whether they are the same object.

| test | (1) touched | (2) read | (3) same? |
|---|---|---|---|
| a constant history is no history (level 3.1 and "normal"; rock or not) | `water_surface_bl`, `z_bl` each step | `water_surface_bl` on the network, and every field written (`z`, `h`, `water_surface`, `b`, `z_floor`) against the run with no history, to the bit | yes for the boundary field; the fields are what it drives, compared as an identity |
| the water surface at base level moves with the bed (rock or not) | `water_surface_bl`, `z_bl` | `z_bl` and `water_surface_bl` on the network against the history at the last step's end (exact equality); `h` written against a fresh solve of the flow over the final bed with that boundary | yes; the depths are checked by an identity (same flow, same boundary), which shows that the step was solved at the boundary written (break B5) |
| a fall at normal depth everywhere is the fall under normal flow | `z_bl` in the outlet's normal-depth row | the bed `z` of the whole reach against the run under normal flow | no: it is the consequence, on purpose, as a check against a solver that was not touched; tolerance measured |
| `z_bl` set between calls is `base_level` in time (rock or not) | `z_bl` in the call | the bed against a run that sets `z_bl` on the network between calls | no: consequence, against the path that existed before |
| a water surface in time is taken as it is (base level held or falling; rock or not) | `water_surface_bl` from `water_level(t)` | `water_surface_bl` and `z_bl` on the network (exact); `h` against a fresh solve | yes |
| a water surface in time needs backwater | the check in `evolve` | the `ValueError` | yes |
| the process takes `base_level` with backwater (rock or not) | the hand-over in `DiffusionProcess.step` | `z_bl`, `water_surface_bl` and the bed after `SandBed.step` against the solver's own run; the depth at base level (2.4 m) | yes |
| the process takes a water surface in time | the hand-over, and the write at binding | `water_surface_bl` at binding and after a step; the bed against the solver's run | yes |

The rock case (iv of the brief) is the `rock=True` half of five of these.

One assertion I wrote and removed: that the depth at the outlet node equals the lake
level less its bed. It failed (4.70 m against 4.15 m): the outlet node is one cell
(2 km) above base level and the lake there (4.4 m deep) is shallower than normal depth
(5.5 m), so the profile draws down and is not level. A derived expectation, not an
identity; the fresh-solve identity replaces it.

**Each test shown to bite** (`bite.py`, output `bite_all.out`): the script breaks the
new code one way, runs the 17 tests, restores the file and prints `git diff --stat`,
which is empty after the last break.

| break | tests that fail |
|---|---|
| B1 level as `z_bl + (level_0 - z_bl_0)` | constant history [3.1] x2; level moves with the bed x2 |
| B2 the level does not move with the bed | level moves with the bed x2; process `base_level` x2 |
| B3 `base_level` not taken with hydraulics | level moves x2; fall against normal flow; between calls x2; water surface in time with a falling base level x2 |
| B5 level written, but the step solved at the old level | level moves x2 (the fresh-solve assertion) |
| B4 `water_level` in time not taken | water surface in time x4; process water surface |
| P1 the process hands no `water_level` on | process water surface |
| P2 the process hands no `base_level` on | process `base_level` x2 |

(B5 also fails the normal-flow comparison, because the break itself touches
`hyd.water_level` where there is no hydraulics; that failure is the break's, not a
finding.) The constant-history tests with "normal" pass under every break of the
level, as they should: "normal" has no level to move.

## 5. Bit identity with `base_level=None`

`bit_identity.py`: six short runs (backwater with a level and with a normal outlet,
each without and with rock; `base_level` under normal flow, without and with rock).
Hashes at b1d4be3 in `bit_identity_before.out`; the same six hashes after every
change to `src/` (diffed at each commit). The backwater, rock-backwater, forcing,
rock and base-level-field tests: 57 passed before (`tests_before.out`).

## 6. Measured (verbatim from `measure.out`)

    fall over  1000 yr: max |z backwater - z normal flow| = 4.3168e-04 m; largest bed change under normal flow = 0.0999 m
    fall over 10000 yr: max |z backwater - z normal flow| = 4.3181e-05 m; largest bed change under normal flow = 0.1000 m
    rock False: z_bl 0.59999999999999998, water_surface_bl 3; max |h written - h of a fresh solve| = 0.00e+00 m
    rock True : z_bl 0.59999999999999998, water_surface_bl 3; max |h written - h of a fresh solve| = 0.00e+00 m
    tol 1e-06, rock False: max |z between calls - z in call| = 2.689e-09 m; max |z in call - z with base level held| = 9.954e-02 m
    tol 1e-10, rock False: max |z between calls - z in call| = 1.421e-14 m; max |z in call - z with base level held| = 9.954e-02 m
    tol 1e-10, rock True : max |z between calls - z in call| = 5.329e-15 m; max |z in call - z with base level held| = 6.971e-02 m

The difference from normal flow falls tenfold where the fall is ten times slower.

Under backwater, `z_bl` set between calls is not `base_level` in the call to the
bit, as it is under normal flow: every call of `evolve` solves the flow again over
its first bed, with the boundary already moved, and starts Newton from there, where
a step inside a call starts from the depths of the step before. The two agree to
the tolerance of the solve (2.7e-9 m at the default `tol = 1e-6`).

## 7. Not done, and limits

- **The compound channel** (`floodplain=True`, `CompoundChannelFlow`) has no test of
  its own. It shares the mechanism (its boundary reads the same two fields); a smoke
  run moved the boundary as expected with no warnings (`measure.out`, last block).
- **The BMI** takes no function from YAML, as for `base_level` today; a
  `water_level` in time is set on the process after `initialize` (its docstring says so).
- **Checkpoints**: a `lambda` as `water_level` on a process cannot be pickled, as
  for `base_level`; `FluvTree.save` names the attribute.
- **A base level that moves in `x`** is not part of `base_level` (it is read from
  the network between calls, as before).
- **A rise of the water surface above the banks or a fall through critical depth**
  was not exercised beyond the existing critical-depth control.
- The long tier was not run.

## 8. A side observation for AW (not from this change; identical on main)

`self_formed_fall.py`, output `self_formed_fall.out`. A **self-formed** sand reach
(valley 1500 m, channel 60.7 m, not wall-bound) under backwater with a normal
outlet, base level lowered 1 m in 100 yr with `network.set_z_bl` and then held.
Under normal flow the bed settles 1.000 m lower everywhere by 500 yr. Under
backwater it does not: at 2000 yr the head is 1.226 m lower, the middle 0.229 m
*higher*, the outlet 0.907 m lower, with the outlet section 2.19 m deep and 155 m
wide against 4.90 m and 60.7 m at the start. The numbers are the same on main
(b1d4be3), and at a step of 0.25 yr with `tol = 1e-9` they change in the second
digit only, so it is the model and not the step. The wall-bound reach of the tests
does not show it (it follows normal flow to 4e-4 m). I measured it and did not
chase the cause; it bears on any run in which a self-formed channel under backwater
meets a moving base level.

## 9. Whole default tier

`python tests/run_tests.py -j 8` (the repository's runner; pytest-xdist is not
installed), on the code at c5a563d. Last lines of its output:

    every file (tier default): 1318 passed, 0 failed, 4 skipped or expected to fail, in 171 s (100 files, 105 jobs, 8 workers)
    longest: 78 s test_scaled_hydraulics.py; 67 s test_relief_floor.py; 53 s test_evolving_channel.py

Before the change the same five related files gave 57 passed (`tests_before.out`);
main's last recorded default tier was 1293 passed (docs/analysis-rock-backwater/NOTES.md),
and this branch adds 17 tests here. The six bit-identity hashes are unchanged at the
branch tip.
