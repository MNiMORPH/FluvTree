# `width_mode` with backwater

**COMPLETE** (2026-12-10)

Question: can `backwater=True` work with `width_mode` (how a channel meets its valley walls)? On `main` (b1d4be3)
`DiffusionProcess` raises `NotImplementedError("width_mode is written for normal flow: no backwater or floodplain")`.
Branch `feature/backwater-width-mode`, worktree `~/models/FluvTree-backwater-width-mode`, from `main` at b1d4be3.

## Sources read

- `src/fluvtree/processes/alluvial.py` (whole file).
- `src/fluvtree/solvers/diffusion.py`: module docstring (lines 44-47), `__init__` (100-109), `_take_reach`,
  `_supply_at_head_slope` (152-173), face-flux assembly comment and `_build_faces` (408-490), `_read_floor`,
  `_face_flux_law`, `face_state` (492-538), `cell_length` (870-900).
- `src/fluvtree/width.py` (whole file: `select_channel_width`, `mean_excess`).
- `src/fluvtree/closures/base.py` lines 294-327 (`width_and_flux_in_valley`, `sediment_discharge_capped`,
  `effective_channel_width`).
- `src/fluvtree/solvers/finite_volume.py`: module docstring (1-56), class docstring and `__init__` (75-130), imposed
  width read in `_build_faces` (211-223), `_step_for_transition` (696-740), `_valley_width`, `_capacity_flux`,
  `_coupled_system` (895-915).
- `src/fluvtree/solvers/base.py` `_read_reach` (140-171).
- `src/fluvtree/hydraulics.py` `GraduallyVariedFlow.bind`, `bind_geometry`, `_self_formed_excess`, `_half_range`,
  `_section`, `_evaluate` (198-300).
- `docs/DESIGN-master-equation-capped-width.md` lines 1-40; `docs/DESIGN-general-width.md` lines 200-270 (Sect. 8-9);
  `docs/PLAN-simple-models-and-width-bridge.md` (grep: rows 1-2 of its table, fixed width with backwater).
- `tests/test_valley_width_modes.py` lines 1-80; `tests/test_backwater.py` (the `_reach` builder, the normal-outlet
  tests, `engineered=True`, the process test).

## Step 1: findings

### 1. The `width_mode` values and what each computes

`DiffusionSolver.__init__` accepts `None`, `"valley"` and `"capped"` (`src/fluvtree/solvers/diffusion.py:101-102`);
`DiffusionProcess` passes it through (`processes/alluvial.py:139-148`, `312-314`) and `SandBed` exposes it
(`alluvial.py:448`); `GravelBed` does not (a `GravelClosure` reaches it only through `DiffusionProcess`).

- `None`: no width mode. The solver is the one `valley_confined` picks (`alluvial.py:315-319`): confined, the
  `FiniteVolumeSolver`; unconfined, GRLP's stencil on the `DiffusionSolver`.
- `"valley"`: the flow fills the valley wall to wall. Every face carries
  `closure.sediment_discharge_fixed_width(Q, S, B_valley)` (`diffusion.py:504-508`, `_face_flux_law`), with
  `b = B_valley` (`face_state`, `diffusion.py:523-524`).
- `"capped"`: the channel self-forms until its width reaches the walls, then is wall-bound. Every face carries
  `closure.sediment_discharge_capped(Q, S, B_valley)` (`diffusion.py:509-510`), which is
  `width_and_flux_in_valley(Q, S, B_valley)[2]` (`closures/base.py:319-322`): `b = min(channel_width(Q, |S|), B)`
  from `fluvtree.width.select_channel_width` (`width.py:78-80`), the self-formed law where the channel keeps its own
  width and the fixed-width law at `b` where it is wall-bound (`closures/base.py:307-317`).

Both modes run on the `DiffusionSolver`'s conservative face-flux assembly (`diffusion.py:408-421`), Picard with `tol`
default 1e-4 (`alluvial.py:250-253`), and allow `niter`, `gravel_attrition` and a tapered `z_floor`
(`diffusion.py:492-500`). Refused: `valley_confined=False` (`alluvial.py:213-216`), backwater and floodplain
(`alluvial.py:217-220`), rock (`alluvial.py:203-207`); a Lake and `base_level` raise at `step`
(`alluvial.py:367-378`).

### 2. What the backwater solver already does under another name

The `FiniteVolumeSolver` uses the same width rule: its module docstring (`finite_volume.py:16-24`) names
`TransportClosure.width_and_flux_in_valley` and says it is "the same one that DiffusionSolver uses in its width
modes". With backwater, the cross-section of `GraduallyVariedFlow._section` (`hydraulics.py:250-274`) selects the
width with the same `select_channel_width` (`hydraulics.py:263`, `271`):

- `"capped"` is the backwater solver's default (`valley_confined=True`, no `b_engineered`):
  `b = min(b_self, B)`, with `b_self` the closure's self-formed width at the friction slope of the varied flow
  (`friction_slope_self_formed(h)`, `hydraulics.py:261-262`), as AW decided on 2026-11-26
  (`docs/DESIGN-general-width.md` Sect. 9: under backwater the width proposal is made from the hydraulic state, not
  from `Q` and bed slope alone). At normal flow the friction slope is the bed slope, so the two are one rule. One
  numerical difference, not in the rule: in a cell that holds the place where the channel meets the walls, the
  backwater section takes the cell's mean of `min(b_self, B)` (`mean_excess`, `hydraulics.py:264-267`, `376-380`)
  instead of the sharp choice at a face; it returns to the sharp choice as the cell shrinks (`width.py:28-44`).
- `"valley"` is the backwater solver with the channel width set to the valley width. Two spellings exist: the
  imposed width `b_engineered = B` (`finite_volume.py:211-223`, read by `hydraulics.py:220`; the `engineered=True`
  reach of `tests/test_backwater.py`), or a closure with no self-forming theory (`self_formed = False`), for which
  `select_channel_width` returns the valley width (`width.py:76-77`, rule 3 of its docstring) and the section takes
  the fixed-width friction slope (`hydraulics.py:270-272`). Checked here that the two give bit-identical beds,
  depths and widths after 6 steps of 5 yr under a backwater (water level 3 normal depths, 400-km sand reach, B =
  1500 m and 3000 m): max differences 0.0, 0.0, 0.0 against 7.54 m and 3.99 m of bed change (inline script, run
  2026-12-10).

Runs (`compare_at_normal_depth.py`, output in `compare_at_normal_depth_output.txt`): a 200-km sand reach
(D 0.5 mm, n 0.035, tau_crit_bank 6 Pa, Q 12000 m3/s, dx 2 km), initial slope 1e-4, supply for 1.5e-4, outlet at
normal depth; all three runs on the depth (`hydraulic_radius=False`). DS = `width_mode` on the `DiffusionSolver`
(Picard to 1e-9 m); FV = normal flow on the `FiniteVolumeSolver`; BW = `backwater=True, water_level="normal"`
(for `"valley"`, FV and BW carry `b_engineered = B`). Pasted from the output:

```
width_mode='capped', wall-bound (B = 1500 m), Q_s_0 = 0.809064 m3/s
  DS initial bed: b 1500.000000..1500.000000 m, Q_s 0.414411822..0.414411822 m3/s
  BW initial bed: b 1500.000000..1500.000000 m, Q_s 0.414411822..0.414411822 m3/s
  max|z_DS - z_BW|: after 10 steps 6.753e-09 m, after 400 6.718e-09 m
  bed change over the run (BW): 10.100 m
width_mode='capped', self-formed (B = 1e6 m), Q_s_0 = 0.577249 m3/s
  DS initial bed: b 1513.936965..1513.936965 m, Q_s 0.411737632..0.411737632 m3/s
  BW initial bed: b 1513.936965..1513.936965 m, Q_s 0.411737632..0.411737632 m3/s
  max|z_DS - z_BW|: after 10 steps 1.089e+00 m, after 400 8.435e-06 m
  max|z_DS - z_FV| after 400 steps: 1.090e-05 m
  bed change over the run (BW): 10.100 m
width_mode='valley', valley fill (B = 1500 m), Q_s_0 = 0.809064 m3/s
  max|z_DS - z_BW|: after 10 steps 6.753e-09 m, after 400 6.718e-09 m
width_mode='valley', valley fill (B = 3000 m, wider than the self-formed channel), Q_s_0 = 0.498037 m3/s
  DS initial bed: b 3000.000000..3000.000000 m, Q_s 0.2551004..0.2551004 m3/s
  BW initial bed: b 3000.000000..3000.000000 m, Q_s 0.2551004..0.2551004 m3/s
  max|z_DS - z_BW|: after 10 steps 3.991e-10 m, after 400 1.058e-09 m
```

On the uniform initial bed the width and the flux agree to every printed digit, and the steady beds to 1e-5 m or
better against 10.1 m of change. The self-formed case is the slowest to settle: after 400 steps its FV and BW slopes
are still 5.6e-7 below the target (the DS slope 1e-13), and the 1e-5 m between DS and FV is that, not the rule.

Transient (Part 2: 10 steps of 3e8 s): DS and FV agree to 1.3e-8 m (wall-bound), 2.4e-6 m (self-formed), and BW
differs from both by 0.25 m (wall-bound and valley fill, against 8.6 m of change) and 0.19 to 1.0 m (self-formed).
That difference does not fall with dx (wall-bound: 0.2475 m at 2 km, 0.2584 m at 500 m), so it is not a grid error
of either solver: while the bed adjusts it is not uniform, and the varied flow over it is not normal flow. That is
the backwater itself, not a difference in the width rule.

### 3. What has no counterpart under backwater

Neither value. Both `"capped"` and `"valley"` are rules the backwater solver already applies; what differs is the
solver (Newton on bed and depth together, in place of Picard on the face-flux assembly), and so the options that only
the `DiffusionSolver` has: `niter`, `gravel_attrition` and the tapered `z_floor` with `floor_scale`. Under backwater
these have their own counterparts or none: rock under the alluvium (`rock_K`, the `FiniteVolumeSolver`'s own floor)
in place of the tapered floor; Newton's `tol` in place of `niter`; gravel attrition is refused with
`valley_confined=True` today in any case (`alluvial.py:259-262`).

Not covered by this alias, and left refused:

- `width_mode` with `floodplain=True`. `CompoundChannelFlow` fixes the channel width once, at `bind`, from the
  initial bed slope (`hydraulics.py:563-575`), so its width does not follow discharge and slope node by node as
  `"capped"` does; and `"valley"` (channel wall to wall) leaves no floodplain. See PROPOSAL F below.
- `width_mode` with rock (`rock_K`): refused before backwater is looked at (`alluvial.py:203-207`); unchanged here.

## Step 2: what was built

Both values are aliases (commit f5dacbc, `src/fluvtree/processes/alluvial.py`, `DiffusionProcess.__init__`). With
`backwater=True`:

- `width_mode="capped"` builds exactly what `backwater=True` builds without it (`self._width_mode = None`, so
  `_on_bind` takes the confined `FiniteVolumeSolver` with `GraduallyVariedFlow`).
- `width_mode="valley"` does the same with a shallow copy of the closure whose `self_formed` is `False`, so that
  `select_channel_width` returns the valley width (rule 3 of `fluvtree.width`). I chose this spelling over writing
  `b_engineered = B` on the network: it leaves no field on the network that the user did not set, follows `B` if it
  is changed between steps, and does not touch the closure object the user passed in. The two are bit-identical
  (Step 1, item 2). A `b_engineered` the user does set still takes precedence, as in the backwater solver.
- `niter` and `gravel_attrition` are refused with a message naming the solver (Newton on bed and depth); `tol`
  takes the confined default, 1e-6 m.
- `floodplain=True` with `width_mode` stays refused; the message now says why (the compound channel has one width
  per node, set when the process is bound; a channel that fills its valley leaves no floodplain) and what to use.
- No threshold, tolerance or default was added.

Results on the paths that do not use the alias are unchanged: the width_mode files and `tests/test_backwater.py`
gave "120 passed, 0 failed" before and after (`python tests/run_tests.py -j 4 <the 11 files that grep width_mode>
tests/test_backwater.py`), and `compare_at_normal_depth.py` (DS, FV and BW paths) prints byte-identical output
before and after the change (`diff` of the two outputs: no difference).

## Tests (tests/test_backwater.py, end of file)

1. `test_width_mode_capped_with_backwater_is_the_backwater_default`. Touches: the process's choice of solver and
   width rule. Reads: the bed `z`, depth `h` and width `b` that the solve writes to the network, after 3 steps of
   5 yr under a backwater (water level 3 normal depths, B 1500 m: wall-bound upstream, self-formed in the deep
   water). Same object: yes; an identity (`array_equal`) between the two spellings.
2. `test_width_mode_valley_with_backwater_fills_the_valley`. Touches: the closure view with no self-formed width.
   Reads: `z`, `h`, `b` against the same run with `b_engineered = B`, by `array_equal`; and that the closure passed
   in is left self-formed. Same object: yes.
3. `test_width_mode_with_backwater_refuses_what_its_solver_lacks`. Touches: the refusals. Reads: the exceptions.

Bites (each break a one-line edit of `alluvial.py` from a copy, the three tests run, the file copied back; `git
diff --stat` showed one line changed during each break and `alluvial.py` absent from `git status` after):

| break | result |
|---|---|
| `self._width_mode = None` removed (capped not routed) | 2 failed, 1 passed (tests 1 and 3) |
| `self.closure.self_formed = False` removed | 1 failed, 2 passed (test 2) |
| the closure not copied (`self.closure = closure`) | 1 failed, 2 passed (test 2, the caller's closure) |
| the floodplain refusal off | 1 failed, 2 passed (test 3) |
| the niter refusal off | 1 failed, 2 passed (test 3) |

## Proposals for AW

**PROPOSAL F: `width_mode` with `floodplain=True`.** Left refused. `CompoundChannelFlow` sets the channel width and
bank height of every node once, when the process is bound, from `min(b_self, B)` at the initial bed slope
(`hydraulics.py:563-575`). Options:
(a) keep it refused (now): no physics invented; a channel beside a floodplain is `floodplain=True` alone.
(b) accept `"capped"` with a floodplain as a name for what `floodplain=True` already does. Cost: the name would
promise a width that follows discharge and slope, and this one is fixed at bind; I do not recommend it.
(c) a compound channel whose width follows the capped rule as the bed evolves. That needs a rule for the bank height
as the width changes, which the design notes do not give; it is the dynamic-width work, not an alias.
`"valley"` with a floodplain is a contradiction (a channel wall to wall leaves no floodplain) under any option.

**PROPOSAL B: a user's `b_engineered` with `width_mode` under backwater.** The `DiffusionSolver`'s width modes never
read `b_engineered`; the backwater solver does, and the alias keeps its precedence (an imposed width wins over both
`"capped"` and `"valley"`). Options: (a) keep that (now), the backwater solver's rule; (b) refuse `b_engineered`
together with `width_mode`, so that the two solvers cannot read one network differently. (b) costs one check and a
test.

**PROPOSAL R: `width_mode` with rock under backwater.** Rock with any `width_mode` is refused before backwater is
looked at (`alluvial.py:203-207`), because under normal flow the width modes run on the `DiffusionSolver`. Under
backwater the alias runs the `FiniteVolumeSolver`, which takes rock with backwater (`rock_K`), so the same alias
would carry over with no new physics. Not done: outside this task. Cost if adopted: lift the refusal for the backwater case, one identity test per value.

## Default tier

At 9684100 plus these notes, `OMP_NUM_THREADS=1 PYTHONPATH=src python tests/run_tests.py -j 4`:
"every file (tier default): 1304 passed, 0 failed, 4 skipped or expected to fail, in 294 s (99 files, 104 jobs, 4
workers)". About twice the time expected at 4 workers; the machine's load average was 16 on 16 cores (other
sessions) while it ran.
