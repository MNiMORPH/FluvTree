# Near-critical flow in the implicit solve: four switch-off experiments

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

