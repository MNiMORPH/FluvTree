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

## Step 1: the two modes (`_modes_two`; commit below)

`_modes_two(p)` (static, vectorized; trial_modal.node_modes ported): lam_h, lam_s, P_h of every node from
`_parts_two`'s derivatives. Tests (tests/test_depth_weight.py, 9 cases, subset "flow"): at uniform states
of the gravel section (plain, Debord) and Beaver Creek's, y 1 mm to 1 m over the banks, lam_h and lam_s
equal 1 / the eigenvalues of -M^-1 N (numpy) to 1e-10; in bank (0.001 to 0.3 m below the bank top)
lam_h = (1 - Fr^2) h_K / (kappa S) to 1e-10 and lam_s = 0; P_h^2 = P_h, P_h e_h = e_h, P_h d = 0 to
1e-12 of max |P_h|. Bites (bite.py, bite.out): 9 of 9 fail with N12 halved inside `_modes_two`, lam_h
replaced by h / (kappa S), and P_h replaced by I - P_h.

Defaults before the build: the split-weight notes' default_hash.py at f3af61f (the base) gives
95bc634e74c07fff326eec1e2d5bf388932e69485ba092fe84bb34e323bb7375, the hash those notes record.

## Step 2: the weights of a reach from a held state, and the rows with them (commit below)

Class attribute `depth_weight` (None; "modal"), acting with flow_parts="two" and a fitted friction weight
(`_modal_on`). `_modal_weights(h, sig, H, b)`: per reach psi_h (upper node), psi_s (lower node) by
`_split_pair`'s harmonic form of the ends' lengths, Psi = (1 - psi_s) I + (psi_h + psi_s - 1)(P_h(up) +
P_h(down)) / 2. `_modal_friction`: Psi S(up) + (I - Psi) S(down), summed so that Psi = I/2 is the
trapezoid to the bit. The rows of `_energy_rows_two` and `_rows_two_system` take it from `_Psi_held`
(set by the solve; asking for the rows with nothing held raises).
PROPOSAL (one sentence): the depth mode's length is lam_h (10/3) / kappa, kappa = friction_fit, so that at
kappa 10/3 it is the eigenvalue and in bank, at any kappa, it is the divided channel's fitted length of
decision 5.
Tests (6 cases): flow and coupled energy rows at Psi = I/2 equal the rows as built (fit None, psi 1/2) to
the bit, and differ with the fitted Psi; on a uniform reach (gravel plain, Debord, Beaver; y 3 mm, 3 cm,
30 cm) Psi e_h = psi_h e_h and Psi d = (1 - psi_s) d to 1e-12, and psi_h, psi_s are `_fitted_psi` of
lam / L. Bites: 5 of 5 fail (the modal branch off; psi_s put on the upper node).
