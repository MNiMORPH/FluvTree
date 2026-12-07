# The fitted depth weight in two flows: the build

STATUS: IN PROGRESS

Branch feature/depth-weight-two-flow (worktree ~/models/FluvTree-depth-build), from feature/dynamic-width
at f3af61f. AW (2026-12-07): "I agree with all of your decisions. I note the risk of the two discrete
flow solutions." The proposal and its five-step plan: PROPOSAL.md in this folder.

Decisions (approved):
1. r_h = L / lam_h, lam_h the positive root of the two-row system's linearized characteristic quadratic.
2. Psi = (1 - psi_s) I + (psi_h + psi_s - 1) P_h, the modal projector.
3. Weights lagged: held through each solve (each flow-solve pass, each evolve part).
4. The mirrored floodplain weight goes when the split weight is on (a fitted depth weight under two flows
   always carries the split weight).
5. In bank the divided method's fitted length is corrected the same way ((1 - Fr^2) h_K / (kappa S)), so
   that two flows and the divided method stay identical in bank; the old length stays reachable.
6. A private class attribute now.

## Log (newest at the end)

- 2026-12-07: started. Read PROPOSAL.md, trial_modal.py, the split-weight and two-flow notes, and the
  solver's fitted-weight paths (`_fitted_weight`, `_fitted_outlet`, `_junction_below`, `_faces`,
  `_floor_parts`, `_energy_rows`, `_energy_rows_two`, `_system`).
