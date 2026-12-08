# Sediment at the faces: a channel that changes continuously from cell to cell (2026-11-28)

**Superseded in one part, the same day.** The friction slope of a reach taken from its upstream center, which
this record describes and whose cost in accuracy it measures, was replaced at f269b62 by energy slopes taken from
the energy line at faces and at centers: `../analysis-centered-slope/README.md`. The face sections themselves
stand. Numbers below are of the solver at 5045a44.

**What exists.** `EvolvingChannelSolver` (dc10873; speed-up 5045a44) computes the sediment that crosses the face
between two cells from the section at that face. In the sand river at weak exchange with a doubled supply, the
grid-scale alternation of filled cells and channel cells is gone: at $\Xi = 0.1$ no cell fills in 2,000 yr and no
solve fails, where every second cell from 2 to 44 had filled and 91 solves had failed in 634 yr.

## AW's proposal (2026-11-28)

The alternation came "from our binary rule stating that water from one cell should go into the channel and converge
in the next cell"; "we should have a more principled partitioning from one cell to the next." His proposal: "the
channel hydraulic geometry in any given cell refers to the geometry in the center of that cell, not the upstream
section, not the downstream section. Therefore, we have and must require a continuous change in hydraulic geometry
from the cell upstream through the present cell to the cell downstream." And: "all of these nonlinear terms will
depend on it, including sediment transport capacity."

## What was built

| | Before (to 45848f9) | Now |
|---|---|---|
| Sediment crossing a face | the capacity of the section of the cell above it | the capacity of the section at the face |
| Shape of that section | the cell above | mean bank height, channel width and valley width of the two cells |
| Its friction slope | the cell above | that of the reach: the drop of the energy line between the two centers over their distance |
| Its flow depth | the cell above | the depth at which the face section carries the discharge at that slope |
| Channel and floodplain loads at a face | reconciled between two different sections by the arrival rule | the same section for both cells: channel to channel, floodplain to floodplain |
| The arrival rule (water returning to a channel; water leaving one, by the Rouse profile) | between a cell and the one above | inside a cell, between the face above it and the face below |
| Energy equation between two centers | mean of the two friction slopes (trapezoid rule) | the upstream center's friction slope |
| Exchange, width law | the cell's own section | the cell's own section (unchanged) |
| Supply at a head | divided as the head section's transport | unchanged |
| Outlet | the outlet cell's own section | unchanged (no second center below it) |

## Two things found on the way, each with its numbers

**1. A linearly interpolated water surface does not give a section between the two** (`face_capacity.py`,
`face_capacity_output.txt`). Between a sheet-flow cell carrying 0.896 m³/s and a channel cell carrying 0.849 m³/s,
the face with the mean bank height, width and depth carries 4.399 m³/s at the slope at which it passes the
discharge, or 0.441 m³/s at the mean of the two friction slopes (at which it does not pass the discharge). So the
depth at the face is not interpolated: it is the depth at which the face section carries the discharge at the
reach's slope. With the upstream (sheet) cell's slope, as built, that face carries 1.294 m³/s, 61 % of the water
over its floodplain.

**2. With the trapezoid rule in the energy equation the solve has nothing to hold the channel shape by.** A shape
that alternates from cell to cell (deeper, shallower, deeper) leaves every face mean unchanged, and the trapezoid
rule ties the friction slopes of the centers only in pairs. The Jacobian was close to singular: the first Newton
step of the sand river (supply doubled, $\Xi = 1$, steps of 0.1 yr) asked for 11 m at the head cell and steps
were halved without end. With the friction slope of a reach given by its upstream center, the same run takes 2 to
4 iterations per step. `theta.py` (needs `theta_weight.patch`, not in the tree) weights the two centers:

| Weight of the upstream center | Sand, 14 steps of 0.1 yr | Gravel head floodplain after 2,000 yr, on 1 km / 500 m / 250 m cells |
|---|---|---|
| 1 (as built) | 2 to 4 iterations | 590.293 / 593.122 / 594.639 m |
| 0.75 | 2 to 5 iterations | 592.153 / 594.144 / 595.173 m |
| 0.6 | first step fails | 593.366 / 594.782 / 595.500 m |
| 0.55 | first step fails | 593.787 / 594.998 / 595.610 m |

## Accuracy against the base model (`refine.py`, `refine_output.txt`)

Gravel river, supply doubled, 8 steps of 250 yr, $\Xi = 1$, fast banks; head elevation.

| Model | 1 km | 500 m | 250 m | Extrapolated to zero cell length | On 1-km cells, from its own extrapolation |
|---|---|---|---|---|---|
| Sediment from the upstream cell (45848f9) | 593.262 | 594.728 | 595.473 | 596.218 m | -2.956 m |
| Sediment at the faces (this tree) | 590.293 | 593.122 | 594.639 | 596.156 m | -5.863 m |
| Self-formed finite-volume solver | 594.300 | 595.303 | 595.808 | 596.312 m | -2.012 m |

All three close on the same elevation in proportion to the cell length. On 1-km cells the face scheme is the
coarsest. *Hypothesis for why:* each center's channel is fitted to the friction slope of the reach below it, so
the mean of two centers stands half a cell downstream of the slope it is used with; near the threshold of motion
the gravel load is sensitive to that. The transient benchmark (`../analysis-stage2-benchmark/transient_output.txt`,
regenerated) now reads 4.027 m of 90.57 m for gravel (was 1.041 m) and 0.023 m of 25.44 m for sand (was 0.015 m).
The steady states are unchanged.

## Weak exchange, supply doubled, target steps of 1 yr (`fill_steepen_reopen_*.txt`, solver 5045a44)

| Run | Sediment from the upstream cell (`../analysis-stage3-closing/`) | Sediment at the faces |
|---|---|---|
| Sand, $\Xi = 0.1$ | notch at every second cell from 2 to 44; 91 failed solves; 634 yr in 330 s | no cell at the notch; 0 failed solves; 2,000 yr in 177 s |
| Sand, $\Xi = 0$ | notch cells 0, 2, ..., 54; none reopened; 64 failed solves; 720 yr in 330 s | no cell at the notch for 1,440 yr; 2 failed solves; 2,000 yr in 54 s |
| Gravel, $\Xi = 0.01$ | head at the notch at 0.125 yr; 0.954 yr in 330 s; 1,216 failed solves | head at the notch at 0.125 yr; 9.898 yr in 330 s; 2,528 failed solves |

Sand at $\Xi = 0.1$: the lowest bank height / flow depth is 0.504 at 19 yr and rises again (0.846 at 1,010 yr);
the valley-floor slope near the head peaks at 2.95 times its start; the head channel widens from 2,430 m to
6,490 m. `final_pattern_sand_0.1_40.txt`: at 40 yr the bank height rises smoothly down the reach (0.80 m at the
head, 3.99 m at cell 16).

Sand at $\Xi = 0$ (no exchange and, with $k_n = 8\,\Xi$, no narrowing): the channels shoal for 1,440 yr and then
the whole reach is a sheet. `final_pattern_sand_0_1600.txt`: at 1,600 yr every bank is 25 mm high or less under
0.93 to 1.30 m of flow, with 83 to 88 % of the water over the floodplain. On that sheet the bank heights do
alternate from cell to cell, between one grain (0.5 mm) and 10 to 25 mm, and the run's count of "reopened" cells
(up to 23) is this flicker of a few millimeters; it is not a channel cutting back in.

## Tests (`tests/test_face_sections.py`; 252 in the suite)

- the face of two like cells is their section;
- a face has the mean shape and carries the discharge at the slope of its reach (fails if the face is given the
  upstream cell's shape);
- what leaves a cell is what arrives in the next;
- sand, $\Xi = 0.1$, supply doubled, 12 yr: no cell fills and the bank height does not zigzag (fails on 45848f9,
  where a step had to be split in three, and under the same mutation).
- `tests/test_evolving_channel.py`: the gravel comparison with the self-formed solver now allows 4.5 m (was 1.5 m)
  and 7 % in width (was 0.5 %) on 1-km cells, and requires the difference on 500-m cells to be under 0.6 of that
  on 1-km cells. **These tolerances are mine, for AW to accept or change.**

## Open

- The gravel run at $\Xi = 0.01$ still crawls after its head fills (not diagnosed; before, the sheet sat at 0.951
  of the threshold of motion).
- The first-order error of the face scheme on gravel (above), and whether a center's channel can be fitted to a
  slope centered on it without bringing the alternating mode back.
- On a full sheet (sand, $\Xi = 0$, after 1,440 yr) bank heights alternate at the millimeter to centimeter scale.
- No notch has yet been seen to cut back into a channel.
- `../analysis-stage3-closing/check_head_cell.py`, `which_cause.py`, `sweep.py` and `spill_trial.py` have not been
  rerun on the face scheme; `which_cause.py` and `spill_trial.py` override `_arriving`, whose arguments changed.
- Run speed: 0.07 s per step of 101 cells after 5045a44 (0.195 s before), nearly all of it the root-finding of
  each cell's width.
