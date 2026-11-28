# Stage 3: a channel that closes (work of 2026-11-27; not closed)

**2026-11-28: the solver changed after every run recorded here** (sediment at the faces, dc10873;
`../analysis-face-sections/README.md`, which holds the reruns of `fill_steepen_reopen.py`). The outputs in this
folder are those of the solvers named in the table and have not been regenerated; `which_cause.py` and
`spill_trial.py` override `_arriving`, whose arguments changed, and do not run as they stand.

The account for a reader is `../NOTE-filling-channel.md`. This is the record: each script with the commit of the
solver it was last run on. Rivers: `tests/test_dynamic_against_base.py`.

| Script, output | What it shows | Solver |
|---|---|---|
| `check_head_cell.py` | the sand head cell after the supply doubles, at steps of 0.2 and 0.1 yr | 93dd6df |
| `jacobian_at_failure.py` | the solver's Jacobian against differences of the residual, at the iterate where the run used to crawl | 3101596 (its output: largest mismatch 7e-5 of a block's largest entry; before, 0.44) |
| `gravel_closure.py` | a gravel channel with no exchange filling to the notch and going on | 93dd6df |
| `sweep.py` | aggradation on both rivers across the exchange strengths, two-fold and five-fold supply | 29a6db0 (run while other jobs were running; each run has 20 s of wall time) |
| `which_cause.py` | the sand head-cell run with each part of the arrival rule switched off in turn | 29a6db0 |
| `fill_steepen_reopen.py`, outputs `fill_steepen_reopen_{sand_0.1,sand_0,gravel_0.01}.txt` | weak exchange under a doubled supply, steps of 1 yr halved on a failed solve: filling, steepening, reopening | 771d9fc (same solver code as 93dd6df) |
| `spill_trial.py` (no output file; result below) | trial of letting the load leave from the top of the column down where a channel ends in a filled cell | 771d9fc |

## What was done, in order

0. **The short check** of the plan: where does the run stop? Not at the one-grain floor. It crawled at 1.3 yr with
   the head channel half full. The Jacobian there was wrong (fixed, 3101596).
1. With that fixed, the head channel went on to close by its *width* going to zero at a bank height of 0.25 m, the
   flow having moved onto the floodplain. Hence the two bounds (7f14146): width no less than twice the bank height,
   bank height no less than one grain. The closed state was then reached inside the solve, in 5 iterations.
2. The next step failed in the cell below: the head's sheet delivered 1.9 m³/s of sand to that cell's floodplain,
   where nothing moved it, while its channel, which held all of the water, received nothing. Hence the routing
   (eaaa9a9): between sections the sediment follows the water.
3. With the routing the sand head channel no longer closes at all, and every step length converges.
4. **AW replaced the routing of step 2 (2026-11-27; 29f22aa, 93dd6df).** Asked what the rule was, he first set out
   the simple one (channel to channel, floodplain to floodplain), then: water leaving a channel takes what the
   Rouse profile puts above the bank top; a sheet flow funnels into a real channel below it; the supply at a head
   must be divided between channel and floodplain. For the sand river (Rouse number 2.04) 1.07e-4 of the load
   stands above 0.84 of the depth, so the channel's load now stays in it. I expected the head channel to fill
   under this rule. It does not: bank height over flow depth falls to 0.66 at 2.4 yr and turns back (0.75 at
   6 yr), the two step lengths agreeing, and the transient stays within 0.015 m of the base model.

## Weak exchange: fill, steepen, reopen? (AW, 2026-11-27: "I would expect the channels to fully fill. Then, the
topography should steepen. Then, they should cut back in the notch on the steeper topography. I wonder if these
would require shorter time steps, further iterations, or something else. Test them.")

Measured (`fill_steepen_reopen_*.txt`), supply doubled, 330 s of wall time each:

- **Sand, Xi = 0.1:** runs, to 634 yr in 689 steps with 91 failed solves (each a halving of a 1-yr step as a cell
  closes). Cells fill to the notch from 4.5 yr; the valley-floor slope over the first five cells rises to 2.73
  times its start. No notch reopens (0 cells). The notch cells are every second cell: 2, 4, ..., 44.
- **Sand, Xi = 0:** the same: to 720 yr in 753 steps, 64 failed solves; notch cells 0, 2, ..., 54; slope 2.79
  times its start; none reopens.
- **Gravel, Xi = 0.01:** the head cell fills at 0.125 yr; the run then crawls (0.954 yr after 1,201 steps and
  1,216 failed solves, steps near 5e-4 yr). At 0.914 yr the head cell's sheet is at 0.951 of the threshold of
  motion on a friction slope of 0.01386 (start: 0.005) and carries nothing; its floodplain has risen 1.346 m while
  the cells below have lowered by 0.10 m and less.

So the sand runs of the sweep were slow at the sweep's long steps and not failing; they need steps short enough
to take one closure at a time. The gravel run is something else, at the sheet's threshold of motion; not diagnosed.

The alternation of notch and channel cells is at the scale of the grid. State at 100 yr (Xi = 0.1): a channel
cell carries 1.0866 m3/s in its channel and the notch cell below carries 1.0556 m3/s as a sheet and nothing in its
notch. Hypothesis, not tested: the channel's load arrives in the notch below (water leaving a channel takes only
what stands above the banks, though here all of the water leaves), which keeps that notch filled, and the sheet's
load then funnels into the next channel. `spill_trial.py` tried the extension (water taken from the top of the
column down, so that all of the load leaves where all of the water does), with the committed Jacobian: the run
stalled at 4 yr with 200 failed solves before any cell closed. Inconclusive.

## Open

- The stopped runs of `sweep_output.txt` (weak exchange on sand; gravel at no exchange), not diagnosed.
- A channel that reaches its valley walls is refused by the solver.
- The reopening of a notch has not been run.
- The 0.1-yr sand run takes 2 to 5 iterations a step up to 2.1 yr and then 8 to 34, where the 0.2-yr run takes
  2 to 4 throughout. Not diagnosed. (Under the rule of eaaa9a9 it took 12 to 31, on the switch between "water
  returns" and "water leaves".)
- Answered by `which_cause.py`: the head channel stays open if and only if the supply is divided at the head;
  returning water bringing its load decides whether the run survives a filled head channel; the Rouse profile
  changes nothing for this sand; the two bounds are inactive whenever the channel stays open.
- AW, 2026-11-27, on the head channel more than doubling its width: "Your rapidly widening sandbed river, as
  you've noted, is dynamically nearly equal to what we would expect for a braided river." The model gives the
  combined width and shared depth of the threads, not their number.
- `../analysis-stage2-benchmark/one_sided_partials.patch` (derivatives on one side of the bankfull kink): still
  set aside; the Jacobian has been rewritten since and the patch no longer applies as written.
