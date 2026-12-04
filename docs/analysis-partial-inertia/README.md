# Near-critical flow in the implicit solve: four switch-off experiments

(2026-12-04: `_inertia_fade` is removed from the solver; the floor
`_energy_floor = mu` replaced it. What follows, and the scripts here that set
it, are records and run at commit a308133 or before.)

2026-12-03, after AW's decision to stay with the coupled implicit solve and his
question of how it can manage transcritical states. Solver at c413b69; the
trial options are `trial_options.patch` here, not in the solver
(`_inertia_fade`, `_alpha_unity`, `_head_width_lagged`). Scripts:
`supercritical_fade.py` here; `fill_trial.py` and `gap_trial.py` of
`../analysis-outside-lessons/`.

The idea tried first: fade the velocity head as the flow nears critical, by
1 - Fr^m (the local partial inertia of Fread and others, which HEC-RAS uses for
mixed flow; written from memory at the time and checked against the HEC-RAS
manual since: `../NOTE-velocity-head-fade.md` holds the source, the function
and what differs from the source). Above critical flow the
energy equation is then the diffusive wave, which can be solved from
downstream at any Froude number.

Measured:

- Fixed width (`supercritical_fade_output.txt`; m = 10, 4, 2 against none): at
  Froude 0.68 the head incises 1.2054 to 1.2066 m against 1.2052 m (supply
  x 0.8) and 3.0715 to 3.0747 m against 3.0709 m (x 0.5); at Froude 1.08,
  2.2602 m against 2.2595 m and 5.7476 m against 5.7457 m, with no warning of
  supercritical flow; at Froude 1.37 the run stops where it did without the
  fading (3 yr and 0 yr in 30 s). (The column "warn" counts all warnings: the
  50 at Froude 1.08 without fading are the supercritical warning, one a step.)
- Gravel fill case, failed solves by year 20 (tapered Wong and Parker) and by
  year 60 (Wilcock and Crowe); defaults 36 and 12; no velocity head 7 and 4
  (`../analysis-outside-lessons/README.md`):

| Trial | W-P tapered | W and C | File |
|---|---|---|---|
| fading, m = 10 | 29 | 12 | `fill_fade_output.txt` |
| fading, m = 4 | 40 | 13 | |
| fading, m = 2 | 32 | 5 | |
| velocity head times 0.75 | 34 | 22 | `fill_head_factor_output.txt` |
| velocity head times 0.5 | 36 | 4 | |
| velocity head times 0.25 | 33 | 4 | |
| no velocity-distribution coefficient (alpha = 1) | 125 by year 8, then the 400-s limit | 16 | `fill_alpha_output.txt` |
| velocity head from the width before the step | 42 | 13 | `fill_lagged_width_output.txt` |

- Gap to the base model on 1-km cells (supply x 2, x 0.5; defaults 0.0259,
  0.0326 m): fading m = 10: 0.0342, 0.0337 m; m = 2: 0.0323, 0.0385 m;
  alpha = 1: 0.0260, 0.0326 m; lagged width: 0.0246, 0.0349 m.

What this rules out (interpretation):

- The failed solves of the fill case are NOT explained by near-critical flow:
  fading the velocity head near and above critical flow does not lower them.
  This withdraws the reading in `../analysis-outside-lessons/README.md`.
- Under tapered Wong and Parker only a velocity head of exactly zero lowers
  them (0.25 of it: 33), so its size is not what matters there.
- The velocity-distribution coefficient is not the cause (without it: worse),
  nor is the answer of the energy line to the width inside the solve.
- Not known: what a velocity head of exactly zero removes; why the fixed-width
  run at Froude 1.37 stops (the fading does not help it; its cells are 1,000 m
  where the depth is 0.07 m).

## Fixed bed, flow alone (added the same night, at AW's request)

`fixed_bed.py`; tables `fixed_bed_table.txt` (friction slope: mean of the two
nodes, the default), `fixed_bed_table_psi0.75.txt`, `fixed_bed_table_psi1.0.txt`
(weighted 0.75 and 1 on the upper node). The fading is now a trial option in
the solver, off by default: `_inertia_fade = (m, F_T)`,
sigma = 1 - (Fr / F_T)^m for Fr <= F_T and 0 above, multiplying the velocity
head (HEC-RAS 5.0 User's Manual, Eq. 16-1, after Fread, Jin and Lewis, 1996,
multiplies the inertia terms of the momentum equation by this factor; its
defaults F_T = 0.8, m = 4). The patch `trial_options.patch` holds the other
trial options and an older form of this one.

Three beds (uniform at Froude 1.28; a break from Froude 0.45 to 1.28; the
reverse, with a hydraulic jump), three node spacings, two starts, against an
independent mixed-regime reference on 2-m nodes.

Measured, default friction weight:

- Convergence: without fading 7 of 18 solves do not converge (all at 100 m and
  10 m); with it all 54 do, in at most 21 iterations, and the two starts end
  in the same depths to 4e-10 m. Least dE/dh in the faded solutions 0.63 to
  1.00 (unfaded: -2.70 to -0.64).
- Depth against the reference, faded, on 10-m nodes: more than 500 m from the
  break or jump within 0.0014 of the depth; off by more than 5 % over 90 to
  140 m at the break (largest 0.15 to 0.24 of the depth) and over 30 to 40 m
  at the jump (0.42 to 0.57 at the node beside it: the jump is a ramp).
- On 1,000-m nodes the depth is grossly wrong with or without fading (break:
  9.6 to 10.0 times the reference depth at the node above the break, wrong
  over 8 km; jump: 0.63 to 0.93, wrong over the whole steep reach).

Measured, friction slope of the upper node alone (weight 1), 1,000-m and 100-m
nodes: every solve converges with or without fading; break, largest 0.15 at
the break node, elsewhere 0.002 to 0.058; jump, 0.002 to 0.078.

Reading (interpretation): two things were mixed. The singularity at critical
flow stops Newton's iteration, and the fading removes it. The gross errors on
cells much longer than the backwater length (depth over slope: 20 m in the
steep reach) come from the mean of two friction slopes, which answers a node
that is off normal depth with an error of the other sign at the next node and
does not let it decay; weighting the upper node damps it at once. Not yet
built: a weight that goes from 0.5 on cells short against the backwater
length to 1 on cells long against it.


## A friction weight set by reach length over backwater length (trial, same night)

`fitted_weight.py`, output `fitted_weight_output.txt`. The weight of the upper
node's friction slope, per reach: psi(r) = 1 / (1 - exp(-r)) - 1 / r,
r = L * lam, lam = -(dS/dh) / (dE/dh), the mean of the reach's two nodes; the
derivation is in the script's header. In this trial the weight is LAGGED
(outside Newton; 5 to 10 passes): it is not in the solver. The solver's only
change is that `_friction_weight` may be one value per node.

Measured (fading on; largest relative depth error, and "far" from the break or
jump), weights 0.5 / 1 / fitted, at m 4, F_T 0.8:

| Bed, nodes | max | far | wrong over |
|---|---|---|---|
| break, 1,000 m | 9.6131 / 0.1514 / 0.1514 | 9.6131 / 0.0565 / 0.0341 | 8,000 / 2,000 / 1,000 m |
| break, 100 m | 0.5862 / 0.1869 / 0.1514 | 0.0130 / 0.0071 / 0.0008 | 500 / 400 / 200 m |
| break, 10 m | 0.1514 / 0.2065 / 0.1601 | 0.0014 / 0.0023 / 0.0015 | 140 / 170 / 150 m |
| jump, 1,000 m | 0.6372 / 0.0071 / 0.0040 | 0.6372 / 0.0071 / 0.0040 | 10,000 / 0 / 0 m |
| jump, 100 m | 0.1179 / 0.0768 / 0.0404 | 0.0377 / 0.0000 / 0.0000 | 400 / 100 / 0 m |
| jump, 10 m | 0.5695 / 0.5899 / 0.5700 | 0.0000 / 0.0000 / 0.0000 | 30 / 40 / 30 m |

The 0.1514 at the break node, at every spacing, is the steep reach's normal
depth where the reference has critical depth (ratio of the two, Froude
1.28^(-2/3) = 0.848): the faded equation holds no critical control.

Not measured: the weight inside Newton; any mobile bed; the gap to the base
model, where a weight of 0.55 cost 0.12 m against 0.026 m.

## The weight inside Newton, and a critical control that did not work (plan T1, T2)

- **T1, done.** `_friction_fit = kappa` in the solver (off by default; 7540b57):
  psi(r) with r = kappa L mean(S / h) of the reach's two nodes, its derivatives
  in both Jacobians (checked against central differences: worst column miss
  2e-7 to 4e-6 of the column's largest entry). S / h in place of the section's
  derivatives because those jump at bankfull, and the weight would jump with
  them. `fitted_weight_depth_output.txt`: with kappa = 10/3 the depths are
  those of the exact rule (`fitted_weight_output.txt`) to 0.0003 of the depth
  or better, in 3 to 7 Newton iterations. Without the fading the fitted weight
  converges at 1,000 m and 100 m (jump: 0.0008 and 0.0079) and not at 10 m.
- **T2, tried and NOT adopted.** `critical_control.py`, output
  `critical_control_output.txt`, patch `critical_control.patch` (not in the
  solver). The reach above a node saw that node no shallower than its critical
  depth. On 1,000-m nodes it changes the largest error upstream of the break
  from 0.0340 to 0.0364 to 0.0368 (m 4, F_T 0.8); on 10-m nodes it destroys
  normal flow in the steep reach (error above 5 % over 1,000 to 1,890 m against
  30 to 150 m), because every node of a supercritical reach is shallower than
  its critical depth. The 0.1514 at the break node stays: it is that node's
  own depth, the normal depth of the steep cell it stands for.

## Mobile bed: the face must follow the friction weight (plan T6, first finding)

`gap_fitted_weight_output.txt` (`../analysis-outside-lessons/gap_trial.py`;
gravel, 8 steps of 250 yr; gap of the valley floor to the base model on 1-km
and 500-m cells, supply x 2 / x 0.5). The first six rows were run before the
face followed the weight; the rows with `_friction_fit` and nothing on the
face, after.

| Friction weight | Face | Gap, 1 km | Gap, 500 m |
|---|---|---|---|
| 0.5 (default) | law, three cells (default) | 0.0259 / 0.0326 | 0.0149 / 0.0268 |
| 1 | law, three cells | 1.0028 / 0.5837 | 0.5094 / 0.3064 |
| fitted | law, three cells | 0.9704 / 0.5030 | 0.4769 / 0.2254 |
| 1 | the upper cell's own section (`centers`, `_face_upwind = 1`) | 0.0114 / 0.0237 | 0.0114 / 0.0243 |
| fitted | law, neighbors scaled by 2 (1 - psi) (now part of `_friction_fit`) | 0.0121 / 0.0243 | 0.0117 / 0.0248 |
| fitted, fading m 10, F_T 1 | the same | 0.0200 / 0.0254 | 0.0199 / 0.0258 |
| fitted, fading m 4, F_T 0.8 | the same | 0.0288 / 0.0402 | 0.0283 / 0.0410 |

Reading (hypothesis, tested by the fourth row before the fifth was built):
with psi = 1 the depth of a node is the normal depth of the reach BELOW it, so
the node's section already is the section of the face below. A face that
reaches symmetrically to its neighbors then sits half a cell downstream of
where it should, and the bed is out of place by about half a cell's fall (the
gap halves with the cell). This is also why a weight of 0.55 cost accuracy on
2026-12-03 (0.1233 m), and why the donor-cell face alone, under a weight of
0.5, did (0.9440 m): each is half of a pair. Built: the neighbors' reach in
the face rule "law" is scaled by theta = 2 (1 - psi) of the reach, with its
derivatives in the Jacobian (central differences: no larger miss than without
it, 5e-7 to 4e-6 of a block's largest entry).

## Mobile beds under the two options (plan T6)

Options: `_friction_fit = 10/3` ("fit"), `_inertia_fade = (10, 1)` ("fade").
m 10, F_T 1 and not the HEC-RAS pair because m 4, F_T 0.8 takes a third of
the velocity head at Froude 0.6 and moves subcritical answers (gap table
above: 0.0288 m against 0.0200 m).

**Fixed width, gravel, 1,000-m cells** (`fixed_width_mobile.py`, output
`fixed_width_mobile_output.txt`; 50 yr in 1-yr steps; change of the thalweg at
the head, and the finite-volume solver with normal flow, FV):

| Froude | Supply | neither | fit | both | FV |
|---|---|---|---|---|---|
| 0.68 | x 0.8 | -1.2052 | -1.2034 | -1.2037 | -1.1992 |
| 0.68 | x 0.5 | -3.0709 | -3.0656 | -3.0661 | -3.0514 |
| 1.08 | x 0.8 | -2.2595 | -2.2483 | -2.2489 | -2.2448 |
| 1.08 | x 0.5 | -5.7457 | -5.7128 | -5.7145 | -5.6972 |
| 1.37 | x 0.8 | stops at 3 yr | -3.0082 | -3.0086 | -3.0021 |
| 1.37 | x 0.5 | stops at 0 yr | -7.6291 | -7.6303 | -7.6030 |

With the fitted weight every run is 50 whole steps. The fading takes away the
warning of supercritical flow (50 to 0) and moves the bed by 0.0003 to
0.0017 m. Supply x 2 stops in year 0 under all four: at Xi 0.1 the head's bank
height falls from 0.5881 m to zero in 0.09 yr and a held channel is not erased
(at Xi 1 the run goes through). That is the question of what a held channel
does when it fills, not one of the flow.

**Sand backwater, 2,000-m cells** (`sand_backwater_options.py`, output
`sand_backwater_options_output.txt`; 500 yr in 5-yr steps, width held and
dynamic): the fitted weight is 0.512 to 0.517 and the mean bed differs from
the defaults' by 0.0001 m; the fading changes nothing to 0.0001 m.

**Gravel, dynamic width, against the self-formed solver:** the gap table of
the section above (0.0200 / 0.0254 m with both options against 0.0259 /
0.0326 m under the defaults).

**Gravel fill case** (`fill_fitted_weight_output.txt`): failed solves by year
20 (tapered Wong and Parker) 36 under the defaults, 24 with fit, 26 with both;
by year 60 (Wilcock and Crowe) 12, 12, 13. NOT better, and the head differs:
floodplain at the head 528.2791 m against 524.8639 m, and 519.5742 m against
518.1548 m. Refinement (Wilcock and Crowe, 20 yr, cells 1,000 / 500 / 250 m):
defaults 510.2996 / 509.8486 / 509.6076 m; fit 511.8109 / 510.6797 /
510.0842 m. Both move towards about 509.4 m as the cells shrink, the fitted
weight from about 2.5 times as far. Profiles of the mean bed at 20 yr (run by
hand, not stored): the fill is a mound at the head narrower than a 1-km cell
(rise at x = 0: 5.4 m on 1,000 m, 8.5 m on 250 m, 8.9 m on 125 m, defaults),
with a scour below it that shrinks with the cell (at 1 km: -0.29, -0.25,
-0.13 m) and is deeper under the fitted weight (-1.17 m on 1,000 m, -0.52 m on
250 m). The same volume is stored in every run (4223.1 m2). Not understood:
why the fitted weight deepens that scour, at a face between a cell without a
channel and a cell with one.
