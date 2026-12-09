# The three engine changes AW adopted (2026-12-09)

COMPLETE (2026-12-09)

Branch `feature/engine-three` (worktree `~/models/FluvTree-engine2`) from `feature/door3` at abaf83c. AW: "Adapt
all three" (the changes measured in `not_identical.py`, `docs/PLAN-shared-engine.md`). Commands from the worktree
root with `PYTHONPATH=src /home/awickert/anaconda3/bin/python`.

1. FiniteVolumeSolver takes the step-ratio limit.
2. DiffusionSolver's backward-Euler fallback on `engine.euler_where_below`.
3. DiffusionSolver's Newton on `engine.newton`, with a projection hook for the floor.

## Log

Reference: `hash_runs.py` on abaf83c's source (`git archive abaf83c src` unpacked, PYTHONPATH to it); bed
differences by dumping each case's bed under both sources (`max|dz|`).

### (1) step-ratio limit in `engine.bdf2_weights` (cb118dd)

- `hash_runs.py` against abaf83c: only "fv step ratio 10" and "fv backwater" change; every DiffusionSolver case is
  bit-identical. max|dz| = 1.249e+00 m ("fv step ratio 10", as `not_identical.py` measured) and 1.040e+00 m ("fv
  backwater": its last call takes a 5-yr step with `step_control=False` after the march's last step of 0.38 yr, a
  ratio of 13.09, now backward Euler).
- Tests in `tests/test_bdf2_step_ratio.py`: the FV bed after a step 20 times the last stays >= base level (with
  the engine's old weights: min z = -3.663 m, test fails); the weights the step is solved with at ratios 2.4 and
  2.5 (fails at 2.5 without the limit). 7 passed with the fix, 2 failed without.

### (2) DiffusionSolver's Newton fallback on `engine.euler_where_below` (976464b)

- `hash_runs.py` against commit 1: only "diff floor Newton" changes (still 7 solves, 4 Euler nodes). Beds against
  abaf83c: "diff floor Newton" max|dz| = 3.269e-11 m (as measured before); "diff floor auto", "diff floor Picard",
  "diff capped Newton" 0.000e+00 m.
- The history passed to the engine is `(z_hist, Vhist)` stacked as one (2, n) array: `np.where` on the node mask
  broadcasts over both rows, the same values as DiffusionSolver's `history(euler)`.
- No new test: the change is 3e-11 m, below `tol`, and the bound it keeps is tested in
  `test_bdf2_floor_bound.py` (passes). Floor and Newton files: 79 passed.

### (3) DiffusionSolver's Newton on `engine.newton`

- `engine.newton` gains `project(x)` (applied to each trial state before it is evaluated) and `merit(r)` (the size
  of the scaled residual a damped step must decrease; default `max|r|`). Both default `None`; `hash_runs.py`
  identical after each.
- First attempt with the engine's max-norm line search (and the projection): "diff floor Newton" warned on its
  last step (imbalance 1.87448 m) and moved by 1.707e+00 m; "diff floor auto" by 1.009e+00 m. Diagnosis
  (scratch probe of the line search on that step): along the Newton direction the largest scaled row (row 50,
  the first node over the deep floor) rises as damp -> 0 (1.874 -> 1.875 at damp 2**-10) while the 2-norm falls
  (8.300 -> 8.292). The Jacobian is not exact: `_newton_jacobian` keeps Picard's secant on faces with
  p_eff <= 1, so a Newton step need not decrease every row. DiffusionSolver's own Newton searched on the 2-norm.
- With `merit=np.linalg.norm`, against the tree before (3):

      PYTHONPATH=<tree> python docs/analysis-shared-engine/newton_measure.py run <npz>; ... compare before after
      diff capped Newton   max|dz| = 5.551e-11 m   Newton iterations 48 -> 49
      diff floor auto      max|dz| = 3.713e-13 m   Newton iterations 15 -> 15
      diff floor Newton    max|dz| = 1.719e-11 m   Newton iterations 120 -> 133

  (tol 1e-10 m on the floor cases, 1e-9 m on the capped one; "Newton iterations" = linear solves inside
  `_newton_step` over the run.) "diff floor Newton" keeps 7 solves, 4 Euler nodes, no warning.
- The projection acts: without it (scratch, `project=None`) "diff floor Newton" takes 169 iterations (bed within
  2.1e-13 m) and "diff floor auto", 3 iterations a step and never converged, moves by 1.886 m.
- Test `test_bdf2_floor_bound.py::test_newton_converges_on_the_floor`: Newton alone, five steps, no "did not
  converge" warning and the bed >= floor - 1e-8 m. With `merit=None` it fails (imbalance 1.87448 m).
- Default tier after (3): 1215 passed, 1 failed: `test_gravel_width_modes.py::
  test_valley_gravel_below_the_threshold_of_motion_raises_and_keeps_the_bed`. The Newton step there is NaN (the
  Jacobian's p_eff is 0/0; "Matrix is exactly singular"); the engine counts a NaN trial as no improvement and
  returns the step's start, so evolve wrote the unchanged bed with a "did not converge" warning (imbalance
  7979.48 m) instead of raising. Fixed in DiffusionSolver (a Jacobian that is not finite makes the step's result
  NaN, as its own loop did): the same NonFiniteBedError message as before (41 of 41 nodes); `hash_runs.py`
  identical.

## At the end (a152cb2's code)

- (2) and (3) together against abaf83c (`newton_measure.py run` on each tree, then `compare`):

      diff capped Newton   max|dz| = 5.551e-11 m   Newton iterations 48 -> 49
      diff floor auto      max|dz| = 3.713e-13 m   Newton iterations 15 -> 15
      diff floor Newton    max|dz| = 1.550e-11 m   Newton iterations 110 -> 133

- No test pins a DiffusionSolver hash that changed: nothing re-pinned.
- `PYTHONPATH=src python tests/run_tests.py -j 4`: 1216 passed, 0 failed, in 173 s (89 files, 94 jobs, 4 workers).
- `PYTHONPATH=src python tests/run_tests.py long -j 4`: 43 passed, 0 failed, in 338 s.
- `python -m pyflakes src tests`: 14 messages, the same 14 as on `feature/door3` (compared without line numbers).
- Proposals for AW: the two `engine.newton` hooks, `project` and `merit` (DiffusionSolver passes
  `np.linalg.norm`); DiffusionSolver's Newton now converges on the residual (largest equivalent bed change)
  rather than a full step's change, with the same `tol`.
