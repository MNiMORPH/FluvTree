# Near-critical flow in the implicit solve: four switch-off experiments

2026-12-03, after AW's decision to stay with the coupled implicit solve and his
question of how it can manage transcritical states. Solver at c413b69; the
trial options are `trial_options.patch` here, not in the solver
(`_inertia_fade`, `_alpha_unity`, `_head_width_lagged`). Scripts:
`supercritical_fade.py` here; `fill_trial.py` and `gap_trial.py` of
`../analysis-outside-lessons/`.

The idea tried first: fade the velocity head as the flow nears critical, by
1 - Fr^m (the local partial inertia of Fread and others, which HEC-RAS uses for
mixed flow; from memory, not checked against a source). Above critical flow the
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
