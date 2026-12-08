# Why Newton solves fail (analysis/newton-failures)

STATUS: COMPLETE (see the end)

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
it is used only after a failure, never to cap the doubling after a success: 6 of D's
failures (#6, #12, #16, #19, #22, #25) are a doubled part right after a part that converged.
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

**C (light Beaver Y, two flows, modal weight): Newton's matrix is near-singular.**
At the last iterate of each of the 40 snapshotted failures the condition number of
J (in the solver's columns) is 5e5 to 1.5e11 (`svd.py`); at converged shorter parts of
the same solves, 3e4 to 2e5. The smallest singular vector falls in three families:
- the floodplain split sigma at node 8 (26 solves, 5,418 evaluations, 42 % of C):
  node 8's floodplain is dry (y = -0.06 to -0.09 m) between two wet ones, and its
  sigma enters the rows only through the friction slope sigma |sigma| (the velocity
  head K_f sigma / A_f is zero with K_f), whose derivative 2 |sigma| vanishes at
  sigma = 0; along the failing solves sigma_8 falls from 0.016 to 1.4e-4 and the
  column's norm with it (about 10 |sigma_8|; 0.024 at sigma 0.0023, 0.046 at 0.0047,
  against a median 3 to 4 elsewhere): the root is a double root in sigma_8;
- depth against thalweg at node 9 with the water surface held (8 solves, 1,902
  evaluations), and depths at nodes 5 and 7 just over the bank top (5 solves, 1,698;
  the first part, #0, starts with y = 5.6e-17 m at node 7: the bank-top kink).
The Newton step is then meters in the near-null direction (#59: z_t9 -13 m, h9 +11.7
m), whose terms cancel to 1e-3 in the rows: every column agrees with one-sided
differences at 1e-9 of the step (`rowprobe.py`), but their sum along the step has a
relative error of 1e-6 that is as large as the residual, and the line search accepts
only steps of 2^-20 or less. The Jacobian is not wrong; the problem is singular there.

**E (tributary stripped of its channel, 12 x 5 yr):** near-singular as well (condition
1.7e6 to 2.6e13), the smallest singular vector in the thalwegs of the stripped
tributary's cells (nodes 31 to 66) where channels form and fill again; the classifier
calls all 7 "width" (the width's derivative 1.3e3 to 1.5e5 m per m at the breaking
row). Less fully characterized than A, C, D.

### 3. Costs by cause (costs.py; residual evaluations, each a width solve and a section)

| case | cause | solves | evaluations | share |
|---|---|---|---|---|
| A | failed: width at the threshold of motion | 30 | 12,472 | 92 % |
| A | failed: width-like, less steep (`other`, 300 to 500 m/m) | 6 | 624 | 5 % |
| A | converged | 38 | 474 | 3 % |
| C | failed: near-singular, sigma at a dry floodplain node | 26 | 5,418 | 42 % |
| C | failed: near-singular, depth and thalweg (nodes 5/7, 9) | 14 | 4,121 | 32 % |
| C | failed after the first 40 (not snapshotted; same nodes 7 to 9 in the log) | 13 | 2,468 | 19 % |
| C | converged | 57 | 774 | 6 % |
| D | failed: a channel fills inside the part | 15 | 610 | 23 % |
| D | converged creeping on H = 0 (accepted damping 1/2 each iteration) | 4 | 700 | 26 % |
| D | failed: width (steep at x) | 4 | 1,162 | 44 % |
| D | converged | 21 | 181 | 7 % |
| E | failed: near-singular / steep width | 7 | 1,858 | 67 % |
| E | converged creeping on H = 0 | 5 | 489 | 18 % |
| E | converged | 14 | 417 | 15 % |

Of the hypotheses in the brief:
- **too long a part:** every failure converges at a shorter part (`experiments.py`):
  as a fraction of the failed part, D 0.035 to 0.99, A 0.003 to 0.93, C 0.06 to 0.74,
  E 0.38 to 0.75. The march finds it by halving, one failed solve per halving.
- **kink or jump in the rows:** the bank height H = 0 (D, E: channel filling), the
  width's near-jump at the threshold of motion (A, D), the bank top (C #0, A's
  nodes within cm of it), and the floodplain split at a dry node (C).
- **Jacobian error:** none found. All columns agree with one-sided differences of
  1e-6 to 1e-9 (`jacprobe.py`, `rowprobe.py`, `experiments.py`); the factor-2
  differences against central differences are kinks straddled (H = 0 at an open
  cell; single columns at closed cells, which agree along z_t = z_f to 2.6e-8).
- **width inside the residual:** yes in A (and D's 4 'width' failures): the relaxed
  width is continuous in the state but changes by 10 m within 1e-5 m of depth.
- **stopping rule:** 500 iterations in place of 50 rescue 1 of 30 tested failures
  (A #11, at 182 iterations). The line search: a 2-norm test rescues 2 of 102, a
  non-monotone test (below the largest of the last five) 10 of 102 (`lsvariant.py`).

### 4. Abandoning a stalled solve sooner (replay.py; newtonlog.py NL_STALL=5)
Replay of the logs: stop a solve when max |res| has fallen by less than 10 % over the
last 5 iterations ("stall5"). Evaluations saved, and converged solves it would cut:
A 10,530 of 13,570 (78 %), none; C 8,644 of 12,781 (68 %), 1; D 1,268 of 2,653
(48 %), 2; E 1,274 of 2,764 (46 %), 4; B none of 228 (all converge in a few).
Stopping after 8 evaluated trials without an acceptance in one iteration ("ls8")
adds a little (A 87 % together) but cuts more converged solves.
Run with the rule (a copy of `_newton`, not src/): A 13,570 -> 3,040 evaluations,
57.3 -> 16.9 s, end state bitwise equal to the run without it (both forms); D 2,653
-> 1,151 (50 solves for 44), C 12,781 -> 5,728 (169 solves for 110), E 2,764 -> 1,037:
D, C and E end states differ (z_t by up to 0.77, 0.92 and 6.1 m at single nodes; a
width of a cell without a channel by 390 m in D), because a solve that would have
converged after its stall is cut and the march takes other parts. Wall times of C
and E under load from four parallel runs (C 340 -> 238 s); counts are the measure.

### 5. Proposals (none made in src/; each for AW)
1. Abandon a solve whose max |res| has fallen by less than 10 % over 5 iterations:
   A 78 % fewer evaluations (57 -> 17 s) with its run bitwise unchanged; C 55 %,
   D 57 %, E 62 % fewer, but those runs change (a few solves that recover after a
   stall are cut). The threshold and window are mine, a proposal.
2. Cap the part doubled after a success by the march's own fill forecast, and keep
   the forecast across a part at which a cell is asked to form a channel and none
   forms: removes D's doubled-then-failed parts (6 of 19 failures; the forecast was
   within 0.4 to 10 % of the longest part that converges where it existed); results
   change (other parts).
3. Where the iterate is pinned at a bank height of zero (the channel fills inside
   the part), hold that cell as having no channel and solve the same part again:
   converges in 2 to 5 iterations in 11 of 14 such D solves, in place of the halving
   cascade (#6 to #10: five failed solves to reach a part 0.035 as long); also the
   converged solves that creep onto H = 0 (26 % of D, 18 % of E). Results change
   (the channel is erased inside the part, not at the end of a shortened one).
4. A's width: the relaxation takes the rate at b_old alone, which is zero below
   the threshold of motion and nonzero just above it, so the width goes from b_old
   to the dead band's edge within 1e-5 m of depth; a form that sees the rate
   between b_old and b_eq (or the root of the width equation) would remove 92 % of
   A's cost. A change of the model: AW's decision.
5. C's floodplain split at a dry node: sigma there acts only through sigma |sigma|,
   a double root at sigma = 0; giving such a node a row that does not degenerate
   (as the head nodes have, Gf = L (Sf2 - Sc2)) or regularizing |sigma| would address
   42 % of C's cost; results change.
6. Not worth doing alone: more iterations (1 of 30 rescued), a 2-norm or
   non-monotone line search (2 and 10 of 102 rescued), a better part after a
   failure from the first Newton step (good to 5 % late in D, 6x too long early).
   A better first guess can save at most the converged solves' share (3 to 15 %).

## Open
- E's near-singular direction (thalwegs of the stripped tributary's cells) is
  measured but its mechanism is not traced as C's is.
- C's depth-against-thalweg family (nodes 5/7 and 9, 32 % of C) is not traced
  past the singular vector.
- Proposal 1 for the whole suite: measured on A to D only.

STATUS: COMPLETE (2026-12-08)

## 7. Which end state is right: a reference by step length (2026-12-08, main session)
`reference.py` takes each step of C, D, E as K equal steps (K = 1 to 256; E to 1024 in
`events.py`), today's code ("section" default); `reference_compare.py`; tables in
`reference_out/compare_K64.txt`, `compare_K256.txt`. Largest |z_t - z_t(K=256)|:
C: solver's rule 0.025 m, stall rule 0.93 m (K = 4, 16 within 0.010, 0.004 m; K = 64
alone lands on another branch at node 7, 0.78 m). D: solver's rule 1.94 m (node 1's
channel filled, kept in the reference), stall rule 2.57 m (K = 16, 64 within 0.10, 0.035
m). E: solver's rule 2.74 m, stall rule 6.51 m: the stall rule leaves 10 cells of the
stripped tributary (31-39, 47) without a channel; every other run, at every K, forms all
31 and erases none.
E has no reference: K = 256 against K = 1024, z_t max 0.70 m, median 0.24 m.
`events.py` (birth time of each node's channel, `E_birth_times.txt`, `E_birth_gate.txt`):
- the cut's reset to zero acts rarely (0 or 1 resets before a birth), so it is not the
  cause;
- node 61 (at the junction) forms after 2-3 parts at every K (12.5, 2.5, 0.63, 0.16, 0.06,
  0.015 yr): its birth time is the part length, converging to 0;
- the front of births moving up the tributary advances by alternate nodes (K = 1024:
  51, 49, 47 form at 2.9, 3.8, 4.6 yr; 52, 50 at 5.0, 6.0), and which node of a pair goes
  first changes with K: nodes 44-52 do not converge (K = 256 vs 1024 up to 4 yr apart);
  nodes 31-40 converge slowly (within 0.7 yr);
- with 5-yr steps the births come 10 to 35 yr late (node 31: 52.5 yr against 27.5).
Conclusion: the stall rule is wrong where it differs by meters (channels not formed or
erased); not to be adopted as is. The solver's own rule is right in kind but late, by up
to one part per birth; channel forming is resolved only with short parts.
