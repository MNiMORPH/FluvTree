# Speed of the width root (feature/width-root-speed)

STATUS: COMPLETE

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

### 2. The batched width relaxation (48c9b9d; test c0b8750)
`_width_relaxation` now evaluates the rate at several trial widths per call (rows of
an (m, n) array; `_width_batch_cells` = 1024 cell-points a call, a speed setting
alone, proposed from the cost measured above): the march in chunks of 1, 2, 4, ...
rows; each bisection phase as a tree of 2**d - 1 midpoints (d = 3 at n = 101), walked
with the reference's own decisions, including its stopping test before each
bisection; the bracket's two ends in one call. Illinois steps and the 15 parts stay
one call each. The old routine is kept as `_width_relaxation_reference`.
Identity: bitwise, by construction and by check:
- test `test_the_width_relaxation_is_its_reference_to_the_last_bit` (48 comparisons:
  gravel river, the same with 67 of 101 cells without a balance, Beaver Y in two flows;
  1e-4 to 5e4 yr; 1, 64, 1024, 1e6 cell-points a call). Bites: children of the tree
  swapped, the stopping test inside a tree dropped, lo moved for crossed cells in the
  march, each march chunk restarted from x0: each fails. (Chunk sizes changed: passes,
  as it should; they do not enter the answer.)
- every width relaxation of cases B and D computed both ways and compared bitwise
  (4,389 calls, all equal); end states of B and D bitwise equal to the baseline's.
- default tier: 1100 passed in 88 s (load from two background checks).

### 3. Simplified (2426713), and the first exact saving in Newton (447edb0)
- Trees of bisection midpoints (several bisections per call) cost more in their own
  bookkeeping than the calls they saved: on the 389 width solves captured from case D
  (every tenth), reference 3088 us a solve, batched march + trees 2707, batched march +
  the reference's own sequential bisections 2593 (bitwise equal on all 389). Kept: the
  batched march and the two bracket ends in one call; the bisections one call each.
- On cases A and B (captured, every tenth solve) the batched march gains a few per cent
  only: their march is about one step (A: 49.0 -> 30.2 calls a solve, 2534 -> 2485 us;
  B: 51.2 -> 33.5, 2818 -> 2631 us, under load ~5). It pays where the march is long
  (case D, 23 steps a solve).
- A call of the width's rate (`_section`, only_width, n = 101) is 31.5 us, nearly all of
  it numpy operations on short arrays (`_section` own 16 us, two calls of the transport
  law 9 us, `_flow` 6 us): no single part to remove.
- Newton recomputed, for each iteration's Jacobian, the width of the trial it had just
  accepted. The relaxed (and the held) width is a function of the state alone, so it is
  now passed on (447edb0); the root of the width equation (`_width_relaxed = False`)
  starts from the guess and is still solved again. B and D end states: bitwise equal to
  the baseline's.

### Finding for the main session: most of case D's work is in Newton solves that fail
Instrumented `_newton` (scratch newtonstats.py), case D: 44 Newton solves, 25 converged;
2,697 residual evaluations, 1,791 of them (66 %) in the 19 solves that failed (each then
halves the part). Typical failures: 11 to 19 iterations of one trial each, then a step
whose 30 halvings all leave a depth or a bank height negative; or 15 to 20 trials an
iteration. Case B: 40 solves, all converged, 0.70 trials an iteration. Not changed here:
abandoning a failing solve sooner changes which parts are taken.

### 4. The width's rate in two flows (d479e4e; test 4d8bcff)
In two flows (plain form) `_section(only_width=True)` called `_parts_two` (levels, slopes,
floors, derivatives of both parts) and `_geometry_two` a second time, for the channel's
discharge and area alone. It now forms Q_c = Q - K_f sigma and A_c from one call of the
geometry, as `_parts_two` forms them; the scaled form is unchanged. One call on the
Beaver Y state of case C: 172 us before, 88.9 us after (under load ~5). Test
`test_the_width_rate_alone_is_that_of_the_whole_section_in_two_flows` (48 states: drag,
floor + fitted weight, plain and scaled, 6 and 15 of 15 nodes overbank, widths x0.5 to
x2): bitwise. Bites: Q_c off by a factor 1 + 1e-15; the lean form used in the scaled
form too: each fails.

### Tried and not kept
- A faster root to rounding (Anderson-Bjorck regula falsi with a bisection whenever the
  bracket fails to halve in two steps), in place of 20 bisections + 6 Illinois +
  bisections: on the 389 solves captured from case D it took 57 iterations on average
  (max 65), 78.6 rate calls a solve against the reference's 71.4, 5386 us against 2810,
  and moved the width by up to 4.8e-14 of itself. The balance sits at a corner of the
  rate (as the reference's comment says), where interpolation stalls; the reference's
  sequence is the efficient one. Not committed (scratch fastroot.py).
- Solving the two perturbed widths of `_section_with_partials` (h + dh, H + dh) as two
  rows of one relaxation: estimated, from the costs above, 3 to 6 % of a run (D: 620
  Jacobians x about 1.1 ms saved, of about 11 s), for a change to `_section`'s two-flow
  test of shapes and a per-row stopping test. Not done.

### 5. Identity over the whole suite, and the times
Check plugin (scratch widthcheck.py, `pytest -p widthcheck`): every width relaxation
computed by the new routine and by the reference and compared bitwise (widths and
brackets); every two-flow `only_width` rate compared with the whole section's, row by
row; every width Newton passes on recomputed and compared. Default tier: 1101 passed;
14,075 relaxations, 90,104 two-flow rates, 2,522 passed-on widths, all equal. Long tier:
40 passed; 166,313 relaxations, 1,940,040 two-flow rates, 15,141 passed-on widths, all
equal. (Counts are lower bounds: a worker's count is written at its exit.)

End states of the four cases (z_t, z_f, b, h; A in both forms): bitwise equal to those
of 3939466.

Times, `bench.py`, before (an archive of 3939466) and after (this branch) run one after
the other, case by case, on one core (OPENBLAS 1 thread); load 3.1 to 4.2 on 16 cores
from other jobs. Wall (CPU):

| case | before | after | ratio |
|---|---|---|---|
| B confluence, 40 x 25 yr | 1.76 s (1.76) | 1.55 s (1.55) | 0.88 |
| D doubled discharge, whole | 12.97 s (12.97) | 9.90 s (9.89) | 0.76 |
| D, the two 0.5-yr steps | 12.69 s | 9.64 s | 0.76 |
| A tributary off, 20 yr, both forms | 45.33 s (45.31) | 43.29 s (43.28) | 0.95 |
| C light Beaver Y, 3 x 1 yr, two flows | 164.20 s (164.18) | 78.31 s (78.30) | 0.48 |

An earlier pair, under heavier load (other jobs started during it), gave A 46.48 s
before and 81.84 s after, then 41.53 / 82.11 / 46.30 / 48.70 s in alternation:
single wall times on this machine move by up to a factor of two with the other jobs;
the table above is the quiet pair.

Tiers, 8 workers, run one after the other (load 4.1 to 8.9 from other jobs):
- default: before 72 s (1099 passed), after 74 s (1101 passed: the two new tests). The
  default tier is not set by the width solve.
- long: before 247 s, after 163 s (40 passed each). Its longest job, the light Beaver Y
  over three years (case C), 247 s -> 143 s.

## Open
- Newton solves that fail (66 % of the residual evaluations of case D) are the next
  cost, and a question of the solve's design, not of its speed.
- The two perturbed widths of each Jacobian as one two-row relaxation: estimated 3 to 6 %.
- A call of the width's rate in one flow is ~30 us of numpy operations on short arrays;
  fewer of them would need the rate written anew, beside `_section`.
