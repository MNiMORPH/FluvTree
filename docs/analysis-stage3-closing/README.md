# Stage 3: a channel that closes (work of 2026-11-27; not closed)

The account for a reader is `../NOTE-filling-channel.md`. This is the record: each script with the commit of the
solver it was last run on. Rivers: `tests/test_dynamic_against_base.py`.

| Script, output | What it shows | Solver |
|---|---|---|
| `check_head_cell.py` | the sand head cell after the supply doubles, at steps of 0.2 and 0.1 yr | 76617c9 |
| `jacobian_at_failure.py` | the solver's Jacobian against differences of the residual, at the iterate where the run used to crawl | 3101596 (its output: largest mismatch 7e-5 of a block's largest entry; before, 0.44) |
| `gravel_closure.py` | a gravel channel with no exchange filling to the notch and going on | 76617c9 |
| `sweep.py` | aggradation on both rivers across the exchange strengths, two-fold and five-fold supply | 7f14146 with the routing of eaaa9a9 in the working tree (the same solver as eaaa9a9) |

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

## Open

- The stopped runs of `sweep_output.txt` (weak exchange on sand; gravel at no exchange), not diagnosed.
- A channel that reaches its valley walls is refused by the solver.
- The reopening of a notch has not been run.
- With the routing, a step in nearly uniform overbank flow sits on the switch between "water returns" and "water
  leaves", and the 0.1-yr sand run takes 12 to 31 iterations a step where the 0.2-yr run takes 2.
- `../analysis-stage2-benchmark/one_sided_partials.patch` (derivatives on one side of the bankfull kink): still
  set aside; the Jacobian has been rewritten since and the patch no longer applies as written.
