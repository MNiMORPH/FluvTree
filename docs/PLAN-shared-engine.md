# Plan: one implicit engine shared by the long-profile solvers

STATUS: COMPLETE for this pass (2026-12-09): the extraction of FiniteVolumeSolver's machinery, bit-identical on
every hashed run; both tiers pass. Three changes that are not bit-identical are measured and left for AW ("Open").
Those three were adopted afterwards (AW, 2026-12-09) on `feature/engine-three`; what this plan says "stays" in
DiffusionSolver (its Newton, its Newton fallback) is now on the engine (see "Open, for AW").

Branch `feature/door3-engine` (worktree `~/models/FluvTree-engine`), from `feature/door3` at 88fae02. AW's
decision (2026-12-09): "Extract the shared engine after the demo runs." This branch prepares it, to be applied
after the Whitewater demo; it is not merged into `feature/door3`. Context: `docs/HANDOFF-door3-coupled-engine.md`
(AW's note that the solvers may shrink to front ends of one Newton solver), `docs/analysis-door3/NOTES.md`
step 2 (7) (the structure count). All commands run from the worktree root with
`PYTHONPATH=src /home/awickert/anaconda3/bin/python`.

## What moves

A new module, `src/fluvtree/solvers/engine.py`, holds the numerics that do not know what a field means. Each
solver keeps its physics: residual, Jacobian, fields, boundaries, and the stored quantity.

### The engine's interface

| engine function | the solver supplies | the engine returns |
|---|---|---|
| `bdf2_weights(dt, dt_prev)` | the step and the step before it (`None`: no history) | `(a, b, c)` of `a y^{n+1} - b y^n + c y^{n-1}`; `(1, 1, 0)`, backward Euler, without a history |
| `MAX_BDF2_STEP_RATIO` | (a constant) | `1 + sqrt(2)`, the zero-stability limit of variable-step BDF2 |
| `newton(x, residual, linearize, tol, max_iter, admissible, measure)` | `residual(x)`, the residual of every row; `linearize(x)`, the Jacobian and the factor per row that turns a residual into the measure of convergence (FiniteVolumeSolver: an imbalance into a bed-elevation change [m]); `admissible(x)`, optional, whether a trial state may be evaluated at all (the depths > 0 with hydraulics); `measure(x, R)`, optional, the measure at the last state when the iteration stops short of `tol`; `project(x)`, optional, a trial moved onto its lower bound (DiffusionSolver's floor); `merit(r)`, optional, the size of the scaled residual a step must decrease (default `max|r|`; DiffusionSolver: the 2-norm) | `(x, R, norm, iterations)`; converged is `norm < tol` |
| `euler_where_below(solve, a, history, history_euler, below)` | `solve(a, history)`, one step solved with per-row time weights `a` and history; the history that backward Euler takes; `below(x)`, the rows a solution leaves past their bound | the solve's result and the rows stepped as backward Euler |
| `march(dt, sub, attempt, accept, step_control, max_halvings, growth, shorten)` | `attempt(sub)`, one step of length `sub` from the present state, returning `(result, converged)`; `accept(result, converged, sub)`, which takes it as the new state; `shorten(sub)`, optional, a step chosen ahead (the wall-bound transition with hydraulics) | the length of the next step and the number of steps taken |

The engine's Newton is FiniteVolumeSolver's: the full Newton step, halved up to 30 times until the largest
measured residual falls below its value at the present state; it stops at `max_iter`, or when no halving improves
(the rounding floor). The time history (`_zold2`, `_dt_prev`) and its restart where the problem has changed stay
in `LongProfileSolver` (`base.py`), where they are now, because they are also about what the solver reads from the
network.

### Function by function (line counts at 88fae02, comments included)

| where | lines | what | fate |
|---|---|---|---|
| `base.py` `_bdf2_weights` | 8 | the BDF2 weights | formula to `engine.bdf2_weights`; the method stays, one line, because it reads `_zold2` (tests set `_zold2 = None` alone to force backward Euler) |
| `diffusion.py` `MAX_BDF2_STEP_RATIO` | 6 | the step-ratio limit, with its sources | moves to the engine; `diffusion.py` imports it, so `from fluvtree.solvers.diffusion import MAX_BDF2_STEP_RATIO` still works |
| `finite_volume.py` `_newton` | 26 | damped Newton, normal flow | the loop moves to `engine.newton`; the method stays (tests patch it) as the residual, linearization and measure, about 10 lines |
| `finite_volume.py` `_newton_coupled` | 28 | damped Newton, bed and depths | deleted as a duplicate of the same loop: `engine.newton` with `admissible` (depths > 0); the method stays (tests patch it), about 12 lines |
| `finite_volume.py` `evolve`, the Euler fallback | 18 | rows that BDF2 leaves with h < 0 stepped as backward Euler, re-solved from the step's start | the loop moves to `engine.euler_where_below`; about 6 lines stay |
| `finite_volume.py` `evolve`, the march | 34 | halving on failure, growth by 10 %, no sliver, the transition step | the loop moves to `engine.march`; base level at the step's end, the warning and the history stay as `attempt` and `accept` |
| `diffusion.py` `_newton_step` | 46 | Newton for the face assembly | stays (see "Not bit-identical" below) |
| `diffusion.py` `evolve`, Picard and both Euler fallbacks | about 100 | Picard with an active set and an Euler set that grow inside the iteration; Newton's fallback re-solving from its last bed | stays (see below) |
| `advection.py` | 145 non-blank | an exact sweep, not a Newton solve | stays |
| `evolving_channel.py` | 6160 non-blank | | not touched in this pass (see the last section) |

Expected: about 105 lines leave `finite_volume.py` and about 50 return as front ends; `engine.py` holds about 150
with its docstrings. The package does not get much shorter in this pass. What it gains is that the two Newton
loops of FiniteVolumeSolver are one, and that the next solver to use the engine (EvolvingChannelSolver's Newton
is the same loop) adds only its front end.

## Bit-identical, and how it is checked

`docs/analysis-shared-engine/hash_runs.py` hashes 18 short runs, each path by name: FiniteVolumeSolver with sand
and gravel, confined and not, the regime switch, step halving, a step 10 times the last with `step_control=False`,
rock with the Euler fallback acting, rock with uplift, rock with `base_level`, backwater (with and without an
engineered width, with step control and the transition step, and three iterations without it); DiffusionSolver's
stencil with the step-ratio restart, the capped width mode with Picard and with Newton, and the tapered floor with
Picard, auto (Picard, then Newton) and Newton, the Euler fallback acting in each. It hashes every field written,
the clock, `last_substeps`, `last_iterations`, the step weights, the text of every warning and the number of
solves. Its output before any change is committed first (`hash_runs_before.out`); after each commit the output
must be the same, line for line.

Each change is written to do the same floating-point operations in the same order:

- `bdf2_weights`: the same three expressions.
- `newton`: the state as one array where the coupled solve had two (`x + damp * step` is the same sum, element by
  element, as `z + damp * step[:n]` and `h + damp * step[n:]`); the coupled residual is already in meters, so its
  factor is `1.0`, and `R * 1.0` is `R`. The final measure of `_newton` is kept as its own expression
  (`R * dt / _storage_rows`), which rounds differently from `R * (dt / (a * Jstore))` in the loop.
- `euler_where_below`: `np.where(euler, 1.0, a)` taken on the grown set at once gives what it gives taken in
  turn.
- `march`: the same arithmetic on `sub`, `left` and `t`, in the same order.

### Not bit-identical, left for AW

1. **DiffusionSolver's Newton on the engine's.** Its line search is Armijo on the 2-norm (accept at
   `(1 - 1e-4 a) r0`, down to `a = 2**-14`), with each trial projected onto the lower bound
   `min(floor, src / time_diag)`; it converges when a full step changes no node by `tol`. The engine's accepts any
   decrease of the largest scaled residual, tests admissibility rather than projecting, and converges on the
   residual. Moving it changes its results; by how much is under "Results".
2. **DiffusionSolver's Euler fallbacks on the engine's.** Under Picard the Euler set grows inside the iteration;
   under Newton the step is re-solved from its last bed, and only after a converged solve. FiniteVolumeSolver's
   (the engine's) re-solves from the step's start whether or not the solve converged: the door-3 notes, step 2 (2),
   record that the other two orders left non-converged steps with h = -0.171 m and -3.98 m there.
3. **The step-ratio limit in FiniteVolumeSolver.** It has none: with `step_control=False`, a step 10 times the last
   is taken as BDF2 (the case "fv step ratio 10"), where variable-step BDF2 is not zero-stable. Adopting the limit
   is a fix, and changes that path.

## Cost

- **Speed.** The coupled Newton evaluated the residual and the Jacobian together at the start of a step; on the
  engine's interface the start is a residual and then a linearization, and the depths' step equations at the
  solution are evaluated once more at the end. Two more evaluations of the step equations per solve, measured
  under "Results". The normal-flow path does the same work as before.
- **Tests.** None change: the patched methods `_newton` and `_newton_coupled` keep their names and signatures.
  Both tiers and pyflakes are run at the end.
- **Docs.** `solvers/__init__.py` and `docs/DESIGN-structure-and-naming.md` gain the module; the docstrings of
  `FiniteVolumeSolver.evolve` and `LongProfileSolver` point to it. No CHANGELOG entry: nothing a user sees changes.
- **Goldens.** None: the runs are bit-identical.

## Risks

- A monkeypatched method that the engine no longer calls through `self` would pass a test silently. The methods
  stay, and the solve counts in `hash_runs.py` show that they are still called as often.
- `EvolvingChannelSolver` subclasses `FiniteVolumeSolver` and overrides `evolve` and `_newton` (another
  signature). Nothing here may call `_newton` from a path it inherits; it does not (it has its own march).
- Closures over the march's state (`z`, `h`, `t`) in `evolve` read the state at the time of the call; each
  is written once per accepted step, in `accept`.

## Order of commits

1. This plan.
2. `hash_runs.py` and its output before any change.
3. `engine.py` with `bdf2_weights` and `MAX_BDF2_STEP_RATIO`; `base.py` and `diffusion.py` use them.
4. `engine.newton`; `FiniteVolumeSolver._newton` on it.
5. `FiniteVolumeSolver._newton_coupled` on it.
6. `engine.euler_where_below`; FiniteVolumeSolver's fallback on it.
7. `engine.march`; FiniteVolumeSolver's step control on it.
8. Docs: module listing and docstrings.
9. The structure count before and after; both tiers; pyflakes; this status.

Each code commit is checked with `hash_runs.py` against the "before" output, recorded in "Results".

## EvolvingChannelSolver: what moving it would take (not done in this pass)

- **Its Newton** (`_newton`, about 87 lines) is the engine's loop: full step, up to 30 halvings, accepted on a
  decrease of the largest residual, admissibility tested before evaluating (depths > 0, banks not upside down). On
  the engine it needs: (1) its column scaling (unknowns `(z_t, z_f, eta)`, `eta = h / h_ref`, and sigma in two-flow
  mode), which a front end gives by solving in the scaled unknowns; (2) two more exits, a step that is not finite and
  a residual that has no value (`res is None`, a cell with two widths), which the engine would take as "not
  admissible" or as a stop; (3) a hook on each accepted state, because it carries state that is not in `x` (the width
  `b` of the accepted trial, the fluxes `_F_accepted`, `_last_net_ok`, sigma). (1) and (2) fit the interface with an
  `accepted` callback and a stop on a non-finite step; (3) is that callback. About 50 lines would leave.
- **Its march** (`_march`, about 230 lines) is not the engine's: a failed part is halved or cut to just short of the
  forecast time for a channel to fill; a part that went through is doubled; a part may be retaken at a forecast bank-top
  crossing or a bed-change cap; and between parts channels are erased and formed, or the relief floor is applied. Only
  the halve-on-failure skeleton is common. It stays its own until the engine's march has hooks for "between parts"
  and "retake at a forecast"; that is design work, not extraction.
- **Its time integration** is backward Euler, written into `_system`'s storage rows. BDF2 for it would be new work
  (its two stores and the channel births and erasures each need a history rule), not a move.
- **What fits now:** `newton`, with the callback. What does not: the march, and the time weights.

## Results

### Commits, each with its check

`hash_runs.py` (18 cases, output in `hash_runs_before.out`, taken at be8c515 on 88fae02's code):

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-shared-engine/hash_runs.py
    ...
    all b039eac9d216383bfd7ed208edbbb72dd088f75f4595b4496c2223f30ac408e4

After each code commit the output was diffed against `hash_runs_before.out`: identical, every line, every time.

| commit | change | check |
|---|---|---|
| d4c19af | this plan | |
| be8c515 | `hash_runs.py`, before any change | the "before" output |
| 53d5530 | `engine.py`: `bdf2_weights`, `MAX_BDF2_STEP_RATIO`; base and diffusion on them | identical; `test_bdf2_step_ratio.py` 4 passed |
| 6a8bf3e | `engine.newton`; `FiniteVolumeSolver._newton` on it | identical |
| 97d2061 | `_newton_coupled` on `engine.newton`, its loop deleted | identical; step equations evaluated 244 -> 265 times on the backwater case, best-of-5 time 0.061 s -> 0.062 s |
| 499ba7a | `engine.euler_where_below`; FiniteVolumeSolver's rock fallback on it | identical; `test_rock_under_alluvium.py` 14 passed |
| 908f2ae | `engine.march`; FiniteVolumeSolver's step control on it | identical; `test_backwater`, `test_finite_volume_solver`, `test_rock_under_alluvium` 50 passed |
| 4cf8e65 | docs: the module listings and docstrings | identical |
| 9f5c0f1 | `not_identical.py`: the three changes left for AW, measured | (below) |
| 731c22e | `structure_count.py` with base.py and engine.py, before and after | (below) |

### What moved, by line (`structure_count.py`)

    python docs/analysis-shared-engine/structure_count.py <88fae02 unpacked>/src      (structure_count_before.out)
    base.py              non-blank   291: (a)   210 (72 %)  (b)    34 (12 %)  (c)    0  other   47
    engine.py            (none)
    finite_volume.py     non-blank   825: (a)   419 (51 %)  (b)   208 (25 %)  (c)   55  other  143
    diffusion.py         non-blank  1014: (a)   597 (59 %)  (b)   240 (24 %)  (c)   57  other  120
    advection.py         non-blank   145: (a)    83 (57 %)  (b)    21 (14 %)  (c)    0  other   41
    evolving_channel.py  non-blank  6160: (a)  4538 (74 %)  (b)   893 (14 %)  (c)   65  other  664

    python docs/analysis-shared-engine/structure_count.py                              (structure_count_after.out)
    base.py              non-blank   292: (a)   210 (72 %)  (b)    32 (11 %)  (c)    0  other   50
    engine.py            non-blank   113: (a)     0 ( 0 %)  (b)    96 (85 %)  (c)    0  other   17
    finite_volume.py     non-blank   790: (a)   419 (53 %)  (b)   169 (21 %)  (c)   55  other  147
    diffusion.py         non-blank  1009: (a)   597 (59 %)  (b)   240 (24 %)  (c)   57  other  115
    advection.py         non-blank   145: (a)    83 (57 %)  (b)    21 (14 %)  (c)    0  other   41
    evolving_channel.py  non-blank  6160: (a)  4538 (74 %)  (b)   893 (14 %)  (c)   65  other  664

Reading: FiniteVolumeSolver's own stepping and iteration fell from 208 to 169 non-blank lines, and the module
from 825 to 790; its (a), the physics, is unchanged at 419. DiffusionSolver lost only the step-ratio constant
(1014 to 1009): its Newton, Picard and fallbacks stay (below). The engine holds 113, of which 96 are its four
functions with their docstrings. Over the six modules the count rose from 8435 to 8509 non-blank lines: in this
pass the extraction moves machinery and joins FiniteVolumeSolver's two Newton loops, and does not yet shorten the
package. The plan's estimate (about 105 lines out of `finite_volume.py`, 50 back) was high: the front ends
(`take`, `accept`, `shorten`, the measure and the linearization) take more than estimated.

### The three changes left for AW, measured (`not_identical.py`, `not_identical.out`)

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-shared-engine/not_identical.py
    (1) fv step ratio 10: the step-ratio limit                   max|dz| = 1.249e+00 m
    (2) diff floor Newton: fallback from the step's start        max|dz| = 3.269e-11 m
    (2) diff floor auto: fallback from the step's start          max|dz| = 0.000e+00 m
    (3) diff capped Newton: the engine's Newton                  max|dz| = 5.551e-11 m
    fv step ratio 10                                             largest bed change over the run 3.256e+01 m
    diff floor (Newton)                                          largest bed change over the run 3.548e+00 m
    diff capped Newton                                           largest bed change over the run 2.582e+01 m

Reading: (1) the step-ratio limit moves FiniteVolumeSolver's bed by 1.25 m on a run that changes it by 32.6 m:
there, the two steps 10 times the last are now taken as BDF2 beyond its zero-stability limit; this is a fix, and
the size of what it fixes. (2) Re-solving Diffusion's Newton fallback from the step's start, whether or not it
converged, moves the bed by 3.3e-11 m (tol 1e-10 m) where the fallback acted twice; in "auto" Newton did not
converge in 3 iterations, so the fallback never acted in either form (0 exactly). (3) Diffusion's Newton on the
engine's newton (no floor) moves the bed by 5.6e-11 m (tol 1e-9 m). With a floor, Diffusion projects each trial
onto its lower bound, which the engine's Newton does not do; that case is not measured, and would need a
projection in the engine or a decision that admissibility suffices.

### Both tiers and pyflakes, at 731c22e

    PYTHONPATH=src /home/awickert/anaconda3/bin/python tests/run_tests.py -j 4
    every file (tier default): 1208 passed, 0 failed, 0 skipped or expected to fail, in 191 s (88 files, 93 jobs, 4 workers)

    PYTHONPATH=src /home/awickert/anaconda3/bin/python tests/run_tests.py long -j 4
    long (tier long): 43 passed, 0 failed, 0 skipped or expected to fail, in 394 s (88 files, 43 jobs, 4 workers)

    /home/awickert/anaconda3/bin/python -m pyflakes src tests

pyflakes: 14 messages, the same 14 as at 88fae02 (`git archive 88fae02 src tests`, same command; compared
without line numbers). None is in a file changed here.

## Open, for AW

- The three changes measured above are adopted (AW, 2026-12-09: "Adapt all three"), on `feature/engine-three`
  (worktree `~/models/FluvTree-engine2`); the log and measurements are in
  `docs/analysis-shared-engine/NOTES-three-changes.md`. (1) The step-ratio limit is in `engine.bdf2_weights`, so
  every FiniteVolumeSolver path takes it (1.249 m on "fv step ratio 10", 1.040 m on "fv backwater"). (2)
  DiffusionSolver's Newton fallback is `engine.euler_where_below` (3.269e-11 m). (3) DiffusionSolver's Newton is
  `engine.newton`, which gains two optional hooks: `project` (the floor's lower bound, applied to each trial) and
  `merit` (the line search on the residual's 2-norm, because DiffusionSolver's Jacobian keeps Picard's secant on
  some faces and the max-norm search stalled at 1.87 m on the floor case); 1.719e-11 m on the floor case, 5.551e-11
  m without a floor. Both hooks are proposals for AW to confirm.
- DiffusionSolver's Picard iteration (with the active set and the Euler set growing inside it) is not a Newton
  solve and stays its own.
- EvolvingChannelSolver: its Newton fits the engine with an `accepted` callback (see above); its march does not.
- FiniteVolumeSolver could now expose `step_weights` from the rows `euler_where_below` returns (an open item of
  door 3, step 2); not done, as it is not an extraction.
