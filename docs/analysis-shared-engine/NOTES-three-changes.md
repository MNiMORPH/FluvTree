# The three engine changes AW adopted (2026-12-09)

IN PROGRESS

Branch `feature/engine-three` (worktree `~/models/FluvTree-engine2`) from `feature/door3` at abaf83c. AW: "Adapt
all three" (the changes measured in `not_identical.py`, `docs/PLAN-shared-engine.md`). Commands from the worktree
root with `PYTHONPATH=src /home/awickert/anaconda3/bin/python`.

1. FiniteVolumeSolver takes the step-ratio limit.
2. DiffusionSolver's backward-Euler fallback on `engine.euler_where_below`.
3. DiffusionSolver's Newton on `engine.newton`, with a projection hook for the floor.

## Log

Reference: `hash_runs.py` on abaf83c's source (`git archive abaf83c src` unpacked, PYTHONPATH to it); bed
differences by dumping each case's bed under both sources (`max|dz|`).

### (1) step-ratio limit in `engine.bdf2_weights` (commit 1)

- `hash_runs.py` against abaf83c: only "fv step ratio 10" and "fv backwater" change; every DiffusionSolver case is
  bit-identical. max|dz| = 1.249e+00 m ("fv step ratio 10", as `not_identical.py` measured) and 1.040e+00 m ("fv
  backwater": its last call takes a 5-yr step with `step_control=False` after the march's last step of 0.38 yr, a
  ratio of 13.09, now backward Euler).
- Tests in `tests/test_bdf2_step_ratio.py`: the FV bed after a step 20 times the last stays >= base level (with
  the engine's old weights: min z = -3.663 m, test fails); the weights the step is solved with at ratios 2.4 and
  2.5 (fails at 2.5 without the limit). 7 passed with the fix, 2 failed without.
