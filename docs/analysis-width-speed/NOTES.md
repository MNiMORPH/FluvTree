# Speed of the width root (feature/width-root-speed)

STATUS: IN PROGRESS

Branch feature/width-root-speed, from feature/dynamic-width at 3939466.
Job (main session, 2026-12-08): profile representative cases, then speed up the
width solve (`_width_relaxation`, src/fluvtree/solvers/evolving_channel.py) without
changing its answer; old path kept private as the reference for an identity test.

## Log

### 1. Where the time goes (baseline, 3939466; cProfile; 4 cases run in parallel, load ~2.5 on 16 cores)
Script: `bench.py OUT A B C D --profile` (this folder). Wall times under cProfile:
- A (scaled-hydraulics, tributary off, 20-yr step, plain+scaled): 64.90 s. 74 Newton
  solves, 13,570 `_reduced`, 1,235 spsolve, 16,146 width solves (49.0 s cum, 76 %),
  808,581 `_section` calls. About 10 line-search trials per Newton iteration.
- B (confluence, doubled supply, 40 x 25 yr, no base model): 2.57 s.
- D (doubled discharge, then two 0.5-yr steps): 19.09 s, the two steps 18.64 s (5 parts
  in the second). 3,893 width solves 14.36 s of 19.08 (75 %); `_system` 8.8 s, of it
  `_section_with_partials` 5.5 s (two more width solves per Jacobian).
G calls per width solve, by phase (instrumented copy, scratch):
- D: g0 1, march 23.3, bisect-20 20, Illinois 8, bisect-to-rounding 4.65, parts 15 (= 72).
- B: g0 1, march 1.13, 20, 8, 5.78, 15.
Cost of one `_section(only_width)` call at n = 101 (case D state), m rows of widths
broadcast against (n,) depths: 1 row 30 us, 8 rows 47, 16 rows 75, 32 rows 90, 64 rows 175,
128 rows 289 (about 30 us per call plus 20 ns per cell-point). Each row of the batch is
bitwise equal to the same row evaluated alone.

Consequence: at these sizes the time is the number of calls, not the cells per call.
Evaluating only unfinished cells would not help; evaluating several trial widths in one
call does.
