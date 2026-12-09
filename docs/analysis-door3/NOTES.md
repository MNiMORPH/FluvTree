# Door 3, step 1: rock under alluvium in one implicit solve

STATUS: IN PROGRESS

Branch feature/door3 (worktree ~/models/FluvTree-door3), from main at 446b3be (v0.1.0). Plan: AW's brief of
2026-12-09; design: docs/DESIGN-coupled-implicit-engine.md. All commands are run from the worktree root with
`PYTHONPATH=src /home/awickert/anaconda3/bin/python`.

## Results, in the order they were taken

### (b, before) Hash of the code path without rock, at 446b3be

`docs/analysis-door3/hash_no_rock.py`: a sand Y network (valley-confined and not) and a single reach that switches
regime, 12 steps each of 3e9 s (BDF2 after the first), hashing every `z` and `b`.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-door3/hash_no_rock.py

Output (`hash_no_rock_before.out`):

    1e60655c3dbf2076e5aca05e6eb5cf98ce9d2ca0dd2f3e6b88a37a665c72796e

### (b, after) The same hash at c791e67, with the rock in the solver

Same command; output (`hash_no_rock_after.out`):

    1e60655c3dbf2076e5aca05e6eb5cf98ce9d2ca0dd2f3e6b88a37a665c72796e

Identical: without `z_floor`, the code path is bit-identical to 446b3be on these runs.

### Jacobian of the new blocks against finite differences

`jacobian_check.py`: the Y network (`common.py`), sand, H = 0.5 m, alluvium drawn uniformly from 0 to 3 H at every
node, K = 1e-8, uplift 1 mm/yr, a BDF2-weighted step (a = 1.5, dt = 1e9 s). Central differences of the residual
with a 1e-4 m step, column by column.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python jacobian_check.py

Output (`jacobian_check.out`):

    alluvium row, by z    max|J - J_fd| / max|J_fd| = 2.58e-08
    alluvium row, by z_r  max|J - J_fd| / max|J_fd| = 6.65e-09
    rock row, by z        max|J - J_fd| / max|J_fd| = 6.67e-09
    rock row, by z_r      max|J - J_fd| / max|J_fd| = 1.20e-09
    entries of J_fd above 1e-9 of the largest |J_fd| that J lacks: 0

The alluvium-by-z block carries the closure's own slope derivative, which the solver takes by a forward difference
(relative step 1e-7), so agreement to about 1e-8 is that difference, not a missing term.
