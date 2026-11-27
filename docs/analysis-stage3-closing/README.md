# Stage 3: a channel that closes (work of 2026-11-27; not closed)

The account for a reader is `../NOTE-filling-channel.md`. This is the record: each script with the commit of the
solver it was last run on. Rivers: `tests/test_dynamic_against_base.py`.

| Script, output | What it shows | Solver |
|---|---|---|
| `check_head_cell.py` | the sand head cell after the supply doubles, at steps of 0.2 and 0.1 yr | 93dd6df |
| `jacobian_at_failure.py` | the solver's Jacobian against differences of the residual, at the iterate where the run used to crawl | 3101596 (its output: largest mismatch 7e-5 of a block's largest entry; before, 0.44) |
| `gravel_closure.py` | a gravel channel with no exchange filling to the notch and going on | 93dd6df |
| `sweep.py` | aggradation on both rivers across the exchange strengths, two-fold and five-fold supply | 29a6db0 (run while other jobs were running; each run has 20 s of wall time) |
| `which_cause.py` | the sand head-cell run with each part of the arrival rule switched off in turn | 29a6db0 |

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
