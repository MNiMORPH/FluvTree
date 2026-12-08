# Why Newton solves fail (analysis/newton-failures)

STATUS: IN PROGRESS

Branch analysis/newton-failures, from feature/dynamic-width at 22fa6ab. Queue item 5.
Analysis only; src/ unchanged.

## Log

### 1. Instrument (newtonlog.py, summarize.py)
`newtonlog.py` replaces `_newton` with a line-for-line copy that records every solve
(part, iterations, each line-search trial: refused for a depth or a held bank height
<= 0 'neg', width without value 'none', 'worse' in max |res|, 'ok'), the residual
history, and where the largest residual sits; it deep-copies the solver at the entry
of each failed solve (first 40). Identity: end states of cases D and B bitwise equal
to an unpatched run (44 and 40 solves logged, so the patch was live).
Cases: A, B, C, D of docs/analysis-width-speed/bench.py; E = long-tier
`test_a_tributary_with_no_channel_at_the_junction_cuts_one_again[31-40]`, the first
12 of its 40 steps of 5 yr.

| case | solves | failed | residual evaluations | in failed solves | time in failed |
|---|---|---|---|---|---|
| A scaled-hydraulics, tributary off, 20 yr, both forms | 74 | 36 | 13,570 | 13,096 (97 %) | 49.8 of 52.6 s |
| B confluence 40 x 25 yr | 40 | 0 | | 0 | |
| C light Beaver Y, two flows, modal, 3 x 1 yr | 110 | 53 | 12,781 | 12,007 (94 %) | 84.0 of 93.5 s |
| D doubled discharge, then 2 x 0.5 yr | 44 | 19 | 2,653 | 1,772 (67 %) | 7.1 of 11.5 s |
| E tributary stripped, 12 x 5 yr | 26 | 7 | 2,764 | 1,858 (67 %) | 11.6 of 18.9 s |

(Wall times under load from three runs in parallel.)

### 2. First readings (experiments.py, dirprobe.py, jacprobe.py, jumpfind.py)
Instrument check: every failed solve, run again from its snapshot with the solver's own
`_newton`, fails with the logged max |res| to all digits (D: 19 of 19).

**D (doubled discharge): a channel fills inside the part.** 14 of 19 failures end with
all 30 trials refused before evaluation because a held bank height H at an open node
(node 1 in 13 of them) would go negative; the iterate has crept to H = 1e-13 to 5e-10
m there (accepted damping halving each iteration: trials per iteration 3, 5, 6, ... 30),
with max |res| unchanged for 10 to 20 iterations. 500 iterations: none converges.
Holding that one cell as having no channel (`_closed_fixed[j] = True`), same part:
converges in 2 to 5 iterations in 11 of 14 (#12 31 iterations; #3, #4, #13 not).
Longest part that converges, as a fraction of the part that failed: 0.035 to 0.99
(e.g. 0.035, 0.07, 0.14, 0.28, 0.56 for #6 to #10: the march halves down to it, one
failed solve per halving; 0.91 to 0.99 for #17, #20, #23: the part was a few per cent
too long). The march's own forecast (0.98 H0 / fill rate), where it exists, is close
to the longest part (0.213 vs 0.193, 0.442 vs 0.425, 0.483 vs 0.479, 1 vs 0.968) but
it is used only after a failure, never to cap the doubling after a success: 7 of D's
failures are a doubled part right after a part that converged.
The forecast is absent in 20 of D's 44 solves: dropped after every part at which a
cell with no channel is asked whether one forms (`_march`, `self._fill_rate = None`
under `if born.size:`), even when none forms (before #6: node 2 asked, none formed;
#6 to #11 then run without a forecast and only halve).
Jacobian at these iterates: right; the one column that differs from central
differences by a factor 2 (zf1 -> G0) is the kink at H = 0 straddled by the central
difference (one-sided differences agree with it). At closed cells the single columns
differ the same way (zt and zf each cross H = 0), but along zt = zf (the direction
the closed row allows) the analytic and differenced columns agree to 2.6e-8.

**A (gravel, tributary off): the width jumps at the threshold of motion.** Failures
sit at nodes 15 to 19 (the last cells above the junction), with the water within a
few cm of the bank top. Along Newton's direction at the last iterate of #5 (1.25 yr):
max |res| rises for every damping (2^-1 to 2^-40); the width of node 18 goes from
93.11 m (x) to 103.37 m (its width at the start of the part, b_old) within
d = 2^-15 to 2^-13 of the step: the rate of the width at b_old is exactly zero on
one side (gravel below the threshold of motion: widening and narrowing both zero,
`_section` lines 1985-1989) and slightly negative on the other, and the relaxation
`b = b_eq + (b_old - b_eq) exp(-dt G(b_old) / (b_eq - b_old))` then goes from b_old
all the way to b_eq (10 m away) over a change of the state of order 1e-5 m: R_t of
node 18 changes by 0.25 m between eps = 1e-6 and 1e-5 in h (one-sided differences
-1.27 and -24,632). The Jacobian at x is right (differences of 1e-6 to 1e-9 agree);
the rows are all but discontinuous within 1e-5 m of it. The transition narrows as the
part grows (G dt against 10 m), so short parts converge: A's march ping-pongs between
0.039 yr (converges in 3 to 13 iterations) and 0.078 yr (fails after 50 iterations of
7 to 21 evaluated trials, 400 to 750 evaluations each), seven times.
