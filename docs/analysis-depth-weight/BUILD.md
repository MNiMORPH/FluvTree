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

## Decision 5: the divided channel's fitted length (commit below)

Built: `_fit_ratio`, `_fit_depth`, `_fit_exact`; class attribute `_fit_length`: "exact" the corrected
length, "depth" the length as it was. NOT MADE THE DEFAULT (a departure from decision 5 as approved, for
AW to decide; the default stays "depth", and one line, `_fit_length = "exact"`, switches it): measured,
the corrected length as the default moves 16 tests of the floor and of flow at and above critical, and
taking it only where there is no floor (so that the default solve_flow, with the floor, stays as it
was) moves 8 tests that compare runs with and without the floor. The corrected length is
    X / (kappa S),  X = max(1 - Fr_c^2, 0) h_K(h_b) / h_b * h,   h_b = min(h, H),
Fr_c^2 = Q_c^2 / (g b^2 h^3), Q_c = Q K_c / (K_c + K_f); h_K / h = 1 (wide) or 1 / (1 - 0.8 h / (b + 2 h)) with
the hydraulic radius. Everywhere the length h / S entered (`_fitted_weight`, `_fitted_outlet`,
`_junction_below`, `_junction_rows`, `_faces` with the base-level ghost, `_floor_parts`, the scaled form's
lam, `_energy_rows_two`), and every d rho = c (S dh - h dS) became c (S dX - X dS): X is the section's key
"hfit", differenced as S is (`_energy_rows`, `_section_with_partials`), analytic in `_energy_rows_two`.
`_fitted_pair` takes rho = 0 where both ends' lengths are zero with discharge (both at Fr_c >= 1).
With "depth" no key is added and every expression is the one before (hashes below).
PROPOSALS (one sentence each):
- over the banks the divided channel's X keeps the channel's own Froude number (its share by conveyance)
  and h_K / h held at its bank-top value, continuous through the bank top (the divided conveyance's
  h_K falls as y^(2/3) there, a cusp a state-dependent weight cannot carry in Newton);
- where Fr_c >= 1, X = 0 (psi = 1), as lam_h = 0 where the two-row system has no positive root;
- the default stays "depth" until AW decides, given the two measured alternatives:
  (A) "exact" everywhere (full suite on that state: 746 passed, 16 failed): test_fixed_channel_flow.py
  (converges_to_the_reference[L_Fr0.95_high-10] and [S_Fr2_to_1.2-10]; lower_range_of_two_reaches_one_answer;
  floor_holds_in_both_ranges_of_a_section_with_a_floodplain; floor_holds_the_stability_quantity_at_its_margin;
  stability_limit_says_where_the_fading_is_needed[10.0]); test_floodplain_relief.py
  (relief_zero_is_bit_identical_to_4143c3c); test_floor_on_a_mobile_bed.py (5: the floor's drop at no
  discharge; across a step in bank height; its quadrature [two-10-plain], [U_Fr1.3-10-plain],
  [U_Fr1.3-10-scaled]); test_junction_level.py (jacobian_of_the_flow_rows_at_a_junction[case2]: its bite
  margin 5.85e-3 against > 1e-2, the junction's weight terms zero where the trunk is supercritical);
  test_solve_flow.py (L_Fr0.95_high-10 against the reference, 0.0157 > 0.012; raises without the floor at
  Fr 1.3: it now converges, to normal flow 3.0e-11 m from the floored solve; floored at Fr 1.3: 0 of
  2000 nodes against 2000). Why: at Fr_c >= 1 psi = 1 damps the step itself, so the floor stops acting.
  (B) "exact" only without the floor (754 passed, 8 failed): test_fixed_channel_flow.py
  (flow_between_the_two_ranges_is_as_without_the_floor; lower_range_of_two_reaches_one_answer;
  the_floor_does_not_touch_a_backwater_below_critical_flow; floor_holds_in_both_ranges...;
  floor_holds_the_stability_quantity_at_its_margin; stability_limit_says_where_the_fading_is_needed[10.0]);
  test_floodplain_relief.py (relief_zero_is_bit_identical_to_4143c3c); test_floor_on_a_mobile_bed.py
  (the_floor_leaves_flow_outside_its_ranges_as_it_is_across_a_step_in_bank_height). Why: these compare a
  run with the floor against one without, outside the floor's ranges.
  Consequence of "depth" as the default: two flows with the modal weight are NOT the default divided
  channel in bank (L_Fr0.5_high: 8e-05 to 2.1e-03 m apart, PROPOSAL step 3); they are the divided channel
  given `_fit_length = "exact"`, to 1e-10 m (test, step 3).

Measured (d5_cases.py, .out; pasted). Without the floor, the exact length against the old, relative depth
error against the mixed-regime reference (all nodes but marks and jumps):
      L_Fr0.95_high dx 10    0.01091 (old)  0.0157 (exact)
      L_Fr0.95_high dx 50    0.006132       0.04763
      L_Fr0.5_high  dx 100   0.005165       0.005831
      F_backwater   dx 100   0.0006633      0.0006743
      F_banks_fall  dx 50    5.869e-05      6.219e-05
Where (L_Fr0.95_high dx 50, error at the last six nodes, x 19700 to 19950 m): old +6.1e-06, -2.1e-05,
+7.3e-05, -2.5e-04, +8.7e-04, -3.0e-03 m; exact +1.2e-13, -3.2e-14, -8.5e-15, +1.7e-10, +1.9e-04, +2.3e-02 m.
Measurement: with the exact length the interior nodes are exact to round-off and do not alternate (the old
length alternates in sign node to node over the last six nodes); the error moves to the outlet node,
whose reach runs to the water level given at base level, and is larger there (2.3 cm against 3.0 mm).
Interpretation (hypothesis, the length not computed here): the backwater from the raised level decays
within the outlet's 50-m reach; with psi near 1 the outlet node must take the whole energy difference to
base level in its own row, which a weight fitted to the linearized decay does not represent. The reference
test that reads all nodes (test_solve_flow L_Fr0.95_high-10, 1.2 %) fails under (A) for this reason.

Tests (tests/test_depth_weight.py, 11 cases, each with `_fit_length = "exact"`): in bank (gravel plain,
Debord, Beaver; 1 mm to 0.3 m below the bank top) the divided channel's X / (kappa S) equals lam_h of
`_modes_two` to 1e-10, and "depth" gives X = h; Jacobians against central differences: the divided flow
rows (L_Fr0.95_high dx 50, F_banks_fall and F_backwater dx 500; 1e-6 of max |J|), the flow rows at a
"level" junction (3 cases, 1e-5), the coupled system (test_mixed_regime_flow's gravel river, 2e-5; the sand
backwater with a level at base level and the outlet fit, 8e-6 and 1e-8 at the outlet), the two-flow rows
(F_banks_fall, F_backwater rough+Debord; 1e-6). Bites (bite.out): 3 of 3 with the old length; 3 of 3 with
X's derivative left out of the flow rows; the coupled Jacobian's miss 7.4e-04 (> 2e-5) with the partials
of X zero; 2 of 2 two-flow Jacobians with dX/dh = X/h.
Defaults (default_hash.py, item by item; base f3af61f against this state): "asis" (the split-weight notes'
items as they were) 95bc634e74c07fff326eec1e2d5bf388932e69485ba092fe84bb34e323bb7375 on both, the notes'
own hash; "nofit" (every run with no fitted weight) 0d582ceb4179f0a7236503d8e13b6d4e981de1b11dcdb59bbaf42a547176da82
on both. Suite on this state: 769 passed, 0 failed (430 s, 4 workers); at the base 736 passed, 0 failed.
