# Devices of D-Flow FM, SOBEK-RE and HEC-RAS tried on the gravel fill case

2026-12-03, at AW's request ("attempt all of the experiments based on the other
codes"), after the three reading reports in `../analysis-outside-solvers/`.
Solver at abbae89 (defaults: standard step, transport law at the face from
three cells, kappa 0, bounded widths). The three trial options built for this
are NOT in the solver: they are `trial_options.patch` here (apply it to rerun
the lines that name `_close_and_resolve`, `_flow_pseudo_time` or
`_damped_rescue`).

The case: `../analysis-energy-forms/fill_gravel.py` (gravel, Xi 0.01, banks
0.07 yr, supply twice the initial load, steps of 1 yr). The measure: failed
solves (a solve that does not reach the tolerance; the part of the step is then
shortened) at the same model year. No run accepted an unconverged solve.

## What fails, before any device (`why_fail.py`, `closing_story.py`, `critical_at_failures.py`)

Tapered Wong and Parker, 20 yr, 36 failed solves (`why_fail_wong_parker_tapered.txt`):

- by what stopped the line search: Newton's own step puts a depth at or below
  zero in 16 (steps of thalweg of up to 2.95e4 m: a Jacobian close to
  singular), the iteration count runs out in 13, no smaller residual at any
  length in 6, an open channel's bank at or below zero in 1;
- by year: 5 in year 1, 7 in year 4, 24 in year 19;
- year 19 (`closing_story_wong_parker_tapered_yr19.txt`): cells 0 and 1 have
  no channel; cell 2 holds a channel 4.9 to 8.6 m wide with banks of 0.24 to
  0.32 m (accepted states) in a valley of 500 m, which the solver follows in parts down to
  0.002 yr; that channel then widens to 96 m in 0.07 yr while cell 3's is
  erased, channels 186 and 188 m wide with banks of 1.6 and 1.9 m are formed in
  cells 1 and 0, and both are gone again by the end of the year;
- critical flow (`critical_at_failures_wong_parker_tapered.txt`): once the
  head channel is erased the flow over the valley floor there stands at
  critical flow (least dE/dh over the cells: median -0.028 at the start of the
  failed solves and -0.025 at the start of the converged ones). 30 of the 36
  failed solves and 40 of the 57 converged ones start with a supercritical
  cell. Near-critical flow is the state of this case; it does not by itself
  tell a failed solve from a converged one.

Checked on the way: the residual is a function of the state alone; the
Jacobian's misses against differences are corners (a cell exactly bankfull,
which is where the exchange holds a channel: the width law's `min(h, H)` and
its threshold give different slopes to either side), not missing terms.

## The trials (`fill_trial.py`, `run_batch.sh`, `run_batch2.sh`; accuracy: `gap_trial.py`)

Failed solves by year 20 (tapered Wong and Parker; `trials_wong_parker_tapered.txt`)
and by year 60 (Wilcock and Crowe; `trials_wilcock_crowe.txt`); gap: largest
difference of the valley floor from the base model on 1-km cells, supply x 2
and x 0.5 (`gap_trial_output.txt`; Wong and Parker, Xi 1, fast banks, 2,000 yr).

| Trial | From | W-P tapered | W and C | Gap x 2, x 0.5 [m] |
|---|---|---|---|---|
| defaults | | 36 | 12 | 0.0259, 0.0326 |
| a channel that Newton's step would close is erased and the same part solved again (`_close_and_resolve`) | D-Flow FM | stops: supercritical error | stops: supercritical error | not run |
| pseudo-time term in the energy rows where Newton's step fails (`_flow_pseudo_time`) | SOBEK-RE | 36 (13 such steps taken) | not run | not run |
| damped least-squares step where Newton's step fails (`_damped_rescue`) | SOBEK-RE, in spirit | 36 (82 such steps taken) | not run | not run |
| friction weight 0.55 | D-Flow FM theta | 20 | 10 | 0.1233, 0.0875 |
| friction weight 0.6 | | 20 | not run | 0.2207, 0.1425 |
| no velocity head (`_velocity_head_factor = 0`; a switch-off, not a candidate) | | 7 | 4 | 0.0164, 0.0169 |
| donor-cell face (`_face_rule = "centers"`, `_face_upwind = 1`) | HEC-RAS, D-Flow FM | 6 | 10 | 0.9440, 0.5142 |
| three-cell face from the two cells above (kappa -1) | | 8 | 19 | 0.0329, 0.0466 |
| tapered bank threshold (`bank_taper_exponent = 20`) | | 28 | 4 (head floodplain 516.08 m against 518.15 m) | not run |
| steps of 0.25 yr | bed-change budget | 38 | not run | |
| steps of 0.1 yr | bed-change budget | 11 | 15 | |
| cells of 250 m, 100 m on a 25-km reach (1,000 m: 36) | Samuels' spacing | 30, 75 | not run | |

Sizes computed and not built (`spacing_and_bedslope_output.txt`):

- Samuels' spacing, dx <= 0.15 D / S0: 18 m on the gravel river (cells of
  1,000 m are 56.7 times that), 4,895 m on the sand river (cells of 2,000 m are
  0.4 times that). Finer cells did not reduce the failed solves (table).
- D-Flow FM's bed-slope term as a diffusion of the bed, over the diffusion the
  flow itself gives: 1.4e-3 on the gravel river, 1.6e-4 on the sand river.
  Not built: the grid-scale alternation it was to probe is not what stalls
  the runs under the present defaults.
- A limiter in the law face: not built. The law face carries by ratios, which
  cannot give a negative load (least load at a face in any trial state under
  it: 0 to 1.1e-14 m3/s, never negative, in `../analysis-energy-forms/default_switch/`).

## Reading (interpretation, kept apart from the numbers above)

None of the devices taken from the other codes lowers the failed solves under
both laws without a cost in accuracy. What does lower them under both is
taking the velocity head away, which is not a candidate; it says that the
trouble is the kinetic-energy term where the flow is near critical: the valley
floor of a steep gravel river once its channel is erased, and the small
channels that form and are erased beside it. That is the regime in which
HEC-RAS falls back to critical depth and SOBEK-RE's morphology stops. Open
for AW: what the model should do with near-critical flow over a floor without
a channel.
