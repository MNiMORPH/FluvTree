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
