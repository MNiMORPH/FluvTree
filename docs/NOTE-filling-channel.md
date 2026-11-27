# A channel that fills: what the sand benchmark showed, and what was done about it

First written 2026-11-27 at AW's request ("please document this in a useful way"); **rewritten the same day after
stage 3's first work changed its main conclusion.** The working records, with every script and output, are
`analysis-stage2-benchmark/README.md` and `analysis-stage3-closing/README.md`. Numbers here are from those output
files. Solver: `EvolvingChannelSolver` at 76617c9, branch `feature/dynamic-width`.

## 1. In brief

- The dynamic model returns to GRLP and SRLP at steady state and in transients, on gravel and on sand, at every
  step length tried from 0.1 to 1,000 yr.
- The sand river's failures had **three causes in the solver and one in the model**, all now fixed:
  1. banks faster than the time step (the width equation as a constraint);
  2. a Jacobian that was 44 % wrong beside the bank-stress threshold;
  3. no equation for a channel that has filled (now: a notch one grain deep);
  4. the model kept sediment in the channel when the water had left it.
- **The head channel does not fill when the sediment follows the water.** The filling reported earlier, and the
  feedback offered to explain it, belonged to the old routing (cause 4). This corrects what the first version of
  this note said.
- Still failing: aggradation at weak exchange (sand at $\Xi \le 0.1$; gravel at $\Xi = 0$ with long steps), and
  any run in which the channel reaches its valley walls.

## 2. The setting

| | Gravel river | Sand river |
|---|---|---|
| Grain size | 30 mm | 0.5 mm |
| Discharge | 100 m³/s | 12,000 m³/s |
| Initial slope | 0.005 | 1.5e-4 |
| Valley width | 500 m | 20 km |
| Self-formed channel | 103.7 m wide, 0.588 m deep | 2,429.7 m wide, 4.895 m deep |
| Cells | 101 of 1 km | 101 of 2 km |

Both start at equilibrium; the supply at the head is then changed. Unless noted: full exchange ($\Xi = 1$), the
narrowing default ($k_n = 8\,\Xi$), and banks that respond in a millionth of a year, the limit in which the
dynamic model should return to the base models.

## 3. What works now

**Steady state** (`analysis-stage2-benchmark/steady_output.txt`). The solver's steady slope, width and bank
height equal those computed apart from the solver to within 7e-9 at every node, in all 14 runs, and the channel
ends bankfull. At the fastest banks they are the base model's: slope and width ratios of 0.99911 and 0.99873
(gravel, supply doubled), 0.99973 and 0.99961 (gravel, halved), 1.00000 and 1.00000 (sand, both).

**Transients** (`transient_output.txt`): the dynamic valley floor against the finite-volume base model, and the
two base models (finite volume; the GRLP / SRLP form) against each other.

| River, supply, step | Bed change | Dynamic against base | Base models against each other |
|---|---|---|---|
| Gravel, doubled, 25 yr | 90.57 m | 1.041 m | 2.142 m |
| Gravel, halved, 25 yr | 46.88 m | 0.486 m | 1.179 m |
| Sand, doubled, 250 yr | 24.88 m | 0.014 m | 0.728 m |
| Sand, doubled, 25 yr | 25.44 m | 0.014 m | 0.244 m |
| Sand, halved, 25 yr | 12.02 m | 0.029 m | 0.107 m |

**Step length** (`sand_closing_head_output.txt`): sand with the supply doubled converges at steps of 1,000, 250,
100, 50, 25, 5, 1 and 0.1 yr, with no solve failing. Before, it failed from 1 to 25 yr.

## 4. The four causes

**1. Banks faster than the step** (fixed at db1a23d). With fast banks the bank stress sits a hair above its
threshold, so the width equation tolerates only a hair's change in stress. Corrections to bed, depth and width
together left it by an amount growing as the square of the correction, and the search accepted only slivers. Now
each cell's width equation, which involves that cell alone, is solved exactly at every trial state, and the main
iteration corrects bed and depth. Sand, supply doubled, 250-yr steps: 31 of 70 solves failed before; none of 8
now.

**2. A wrong Jacobian beside the bank threshold** (fixed at 3101596). At a cell whose bank stress was within a
part in ten billion of its threshold, the Jacobian's own differences of the widening rate stepped across the
threshold; one entry was 0.579 where differences of the residual gave 0.262. The width is now differenced through
its root. The run that crawled to a stop at 1.3 yr converged there in five iterations.

**3. No equation for a filled channel** (fixed at 7f14146). Two lower bounds are now part of the solve: the
channel is never narrower than twice its bank height, and its bank never lower than one grain. A filled channel
is that notch; the rest of its cell is one surface, and the whole-cell balance spreads over it what the notch
cannot hold. A gravel channel with no exchange and a doubled supply now comes down to a bank height of one grain
(0.0300 m) at 0.26 yr and stays there, every step converging in at most 4 iterations and conserving bed material
(`analysis-stage3-closing/gravel_closure_output.txt`). Before, that run stopped at 0.28 yr.

**4. Sediment that did not follow the water** (changed at eaaa9a9; **a choice of mine, for AW to accept or
change**). Before: the supply and the channel's load stayed in the channel and the floodplain's load on the
floodplain, whatever the water did. So when a doubled sand supply put most of the water overbank at the head, the
whole supply still entered a channel that carried a fraction of the flow; that channel filled; and the sheet's
load then landed on the next cell's floodplain while that cell's channel was starved. Now, from one section to the
next, where the floodplain's share of the discharge falls, that fraction of the floodplain's load returns to the
channel, and where it rises, that fraction of the channel's load leaves it; the supply at a head arrives in a
channel and follows the water from there. In steady uniform flow nothing moves sideways by this rule: there the
exchange by migration ($\Xi$) acts alone.

## 5. What the head channel does

`analysis-stage3-closing/check_head_cell_output.txt`: sand, supply doubled, head cell.

| Time | Bank height / flow depth, steps of 0.1 yr | The same, steps of 0.2 yr | Width, 0.1 yr |
|---|---|---|---|
| start | 1.0000 | 1.0000 | 2,430 m |
| 1 yr | 0.8412 | 0.8447 | 4,643 m |
| 2 yr | 0.8531 | 0.8534 | 5,108 m |
| 4 yr | 0.8916 | 0.8907 | 5,515 m |
| 6 yr | 0.9120 | 0.9114 | 5,712 m |

The channel widens, runs overbank by about 15 % of its depth for a year or two, and returns towards bankfull at
its new width. It does not fill. Two step lengths agree. This is what AW described: a sand-bed channel that moves
quickly to its next equilibrium.

**What the first version of this note said, and why it was wrong.** It reported the head channel filling within
about a year and a half (bank height 1.29 m after one year), called that the equations' own dynamics, and explained
it by a feedback in which bank erosion returns to the channel what a rise of the bed stores. Those runs were
right for the equations as then written. The filling came from cause 4, the routing; the sign reversal measured in
`storage_sign_output.txt` was real for that system and has not been measured again for this one.

## 6. Does the equilibrium have a channel?

AW, 2026-11-27: "would it be clear in a calculation if the equilibrium just happens to be that the channel
doesn't exist?" It is, by two tests that need no new parameter.

1. **The banks cannot hold a channel.** Widening and narrowing balance at no width wider than twice the depth.
   The solver computes this at the start of a run and refuses to start, stating the $k_w$ and $k_n$ that would
   work.
2. **No channel could move the sediment.** Even a channel of 2:1 carrying the whole discharge is below the
   threshold of motion at the slope available: the lake of `DESIGN-evolving-channel.md`, hole 8. For sand, which
   has no threshold of motion, this never applies.

If neither holds, the equilibrium has a channel, and the same calculation gives its width, depth and slope
(`dynamic_steady` in `tests/test_dynamic_against_base.py`).

With the two bounds of cause 3 this needs no separate rule in the solver: a notch reopens by the same equations
when it can carry more than it receives, and its width then grows with its bank height at 2:1 until the banks
widen it further. That reopening has not yet been run.

## 7. What still fails (`analysis-stage3-closing/sweep_output.txt`)

Aggradation with fast banks, eight steps of 250 yr and eighty of 25 yr, each run given 20 s:

| | Finishes | Stops |
|---|---|---|
| Gravel, supply doubled | $\Xi$ from 1 to 0.01 at both step lengths; 0.001 at 25 yr | $\Xi = 0.001$ at 250 yr; $\Xi = 0$ |
| Sand, supply doubled | $\Xi$ = 1 and 0.3 | $\Xi \le 0.1$ |
| Either, supply five-fold | | the channel reaches its valley walls, which the solver refuses, or the run stops |

Where they finish, bed material is conserved to between 1e-9 and 1e-16 per step, and no cell closes: with the
sediment following the water the channels run overbank (bank height down to 0.69 of the flow depth at
$\Xi = 0.001$) and stay open. The stopped runs have not been diagnosed; a stop may be slowness and not failure.

## 8. To reproduce

With `/home/awickert/anaconda3/bin/python`, from the directory named:

| Script | Shows |
|---|---|
| `analysis-stage2-benchmark/steady.py`, `transient.py`, `sand_closing_head.py` | Sect. 3 |
| `analysis-stage3-closing/check_head_cell.py 6` | Sect. 5 |
| `analysis-stage3-closing/gravel_closure.py` | cause 3 |
| `analysis-stage3-closing/sweep.py` | Sect. 7 (about 15 minutes) |

Tests: 219 in the suite; those of this work are in `tests/test_dynamic_against_base.py`,
`tests/test_evolving_channel.py` and `tests/test_dynamic_guard.py`.
