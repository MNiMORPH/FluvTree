# The fitted depth weight in two flows (flow_parts="two"): a proposal

STATUS: IN PROGRESS

Branch design/depth-weight-two-flow (worktree ~/models/FluvTree-depth-weight), from feature/dynamic-width at 068913d.
AW's request (2026-12-07): "Send an agent to propose how to manage the fitted depth weight."

## Log (newest at the end)

- 2026-12-07: started. Read the two-flow and split-weight notes.
- Step 1 run (modes.py, modes.out): the two modes of the two-flow rows linearized about uniform flow
  on the gravel section (Debord off, on) and on Beaver Creek's section; per-cell factors of each
  weighting. Pasted in "Step 1" below.
- Step 1b (reach_check.py, .out): the depth mode's factor per cell measured in solves on a uniform reach of
  Beaver Creek's section agrees with modes.py's prediction to 2-3 digits for every weighting.
- Trial rows (trial_modal.py): reproduce the build's split_weight="fitted" rows to 5.6e-17 (rows_check.py,
  .out). The exact-length rows do not converge from a bankfull start (a kink at the bank top); lagged
  weights converge (y_trial.py, .out).
