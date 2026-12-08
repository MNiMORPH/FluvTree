# The fitted depth weight in two flows: the build

STATUS: COMPLETE (steps 1 to 5 built and committed; decision 5 built as an option, not the default: AW to decide)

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

## Step 3: the flow solve with the modal weight, lagged (commit below)

`_flow_two_lagged`: passes of `_flow_once_two`, each with Psi formed from the state the pass starts from
and held, until a pass moves the depths by less than tol (`last_modal_passes`). `_flow_only` takes it for
two flows when `_modal_on()`. `_modal_jacobian`: the reaches' Jacobian entries at held Psi (no terms through
the weights). PROPOSAL (one sentence): at most 50 passes (`_modal_passes`; the trials took 4 to 27 from the
solver's start).
Tests (15 cases):
- (a) Beaver Creek's section, uniform reach, 1 cm over the banks, 20-m cells, base level 1 mm up, solved to
  1e-12: the departure's factor per cell upstream (2nd and 3rd cells above the outlet) within 5 % of
  exp(-L / lam_h) = 0.00608. Bites with the depth length h / (kappa S) in `_modal_weights`.
- (b) the split below a valley step (test_split_weight's reach, y 0.1 m, lam_s 5.3 m, cells 100 m): the
  first cell's ratio |d1 / d0| < 1e-2 (exp(-19) takes the next cells to the solve's tolerance). Bites with
  psi_s = 1/2.
- (c) the Jacobian at held Psi against central differences, 1e-6 of max |J| (F_banks_fall plain,
  F_backwater rough+Debord, F_uniform_steeper Debord, dx 500 m; the light Y's junction). Bites with the
  cross terms of Psi left out of `_modal_jacobian` (4 of 4).
- (d) in bank (L_Fr0.5_high, L_Fr0.5_low, dx 100 m): share 0 and the depths of the divided channel (same
  fitted length, decision 5) to 1e-10 m, both solved to 1e-12 (at tol 1e-9 two solves along different
  paths differed by 4.9e-10 m). Bites with the divided channel's old length h / (kappa S).
- (e) the light Y at normal flow, +0.1, +0.5, +1.0 m and the fixed cases (F_backwater, F_banks_fall,
  L_Fr0.5_high at dx 200, 1000 m) converge from the solver's start in at most 30 passes; at the Y the
  creek's depth over its banks at nodes 5-8 changes the sign of its steps at most once. Bites: psi_h = 1/2
  (the Y at normal, +0.1, +0.5 m; at +1.0 m it does not bite, the weight 1/2 has one change there too);
  the weights state-dependent in one Newton solve (no passes; Jacobian without terms through them): 11 of
  11 fail to converge.
- (f) the double solution (below).
  (d) is against the divided channel given `_fit_length = "exact"`; against the default "depth" the two
  differ (decision 5 above).

### The double solution at +0.5 m (test (f); pasted from this session's runs and y_flow.out)
The light Y with base level 0.5 m above normal flow. From the solver's own start (the depths as they
stand, sigma of `_sigma_start`): 27 passes, node 8 OVER its banks by +1.0455e-02 m, phi 0.0531 at node 8,
0.1941 at node 9. Started from the divided channel's solution (or the build's two-flow solution): 11
passes, node 8 IN BANK by -5.0615e-03 m, phi 0 at node 8, 0.3486 at node 9. Each holds the rows at its
own weights (max |G| 4.23e-09 and 1.81e-10; the build's start 2.13e-10). The test pins both: solve_flow
returns the first from its own start; the second is what a solve started in bank reaches. Not chosen
between: both are solutions of the discrete rows.

### The light Y against the old length (y_flow.py, .out; flow alone, no floor, fit 10/3)
Water surface at node 8 less the divided channel's (same length), mm, at normal, +0.1, +0.5, +1.0 m:
      length "exact":  two-split +1.66, +2.55, +12.12, +4.08   modal +3.65, +6.25, +32.49 (other solution
                       +16.98), +2.94
      length "depth":  two-split +1.66, +2.60, +12.88, +4.08   modal +3.97, +7.14, +35.40 (+19.88), +2.94
phi at node 9: modal 0.0674, 0.1002, 0.1941 (0.3486), 0.8474 with either length (the modal form does not
use the divided length but at the outlet's fitted reach); passes 17, 18, 27 (11 from the divided start),
20. The divided channel's own creek moves with the length: node 8 below its banks by 6.12, 10.66, 22.04 mm
("exact") against 6.44, 11.54, 24.95 mm ("depth") at normal, +0.1, +0.5 m.
Measurement: the modal form sits 3 to 32 mm above the divided channel at node 8 below +1.0 m (the proposal
measured 4.0, 7.1, 19.9, 2.9 mm from the build's solution, i.e. the in-bank solution at +0.5 m, with the
old length); with the corrected length the gap is 0 to 2.9 mm smaller (0.32, 0.89, 2.91, 0 mm).

## Step 4: evolve with the modal weight (commit below)

`_newton` forms Psi from the state each part starts from (`_modal_weights` at h, sigma of `_sigma_start`,
the bank heights and widths) and holds it in `_Psi_held` through the part's Newton iteration; the refusal of
a fitted weight with two flows in evolve is lifted for depth_weight="modal" (still refused otherwise).
`_jacobian_two_modal`: the rows' entries in (z_t, z_f, h, sigma), the width following, no terms through
Psi. The bed rows are as built; with a fitted weight on the solver the faces take the divided channel's
fitted weight (`_face_fit`, state-dependent, its derivatives in the Jacobian as for the divided channel).
PROPOSAL (one sentence): the faces keep the divided channel's fitted weight (its length by `_fit_length`)
rather than psi_h of the modal form, so that the bed rows of two flows are the divided channel's machinery.
Tests (3 cases): the coupled Jacobian at held Psi against central differences of the residual, energy rows,
1e-5 of their largest entry (the light Y at normal flow and with the level 0.3 m up; trial measured
8.75e-07); the light Y evolves 3 steps of 1 yr from normal flow and the creek's phi at nodes 5-8 changes
the sign of its steps at most once. Bites: the Jacobian without Psi's cross terms (2 of 2); evolve with the
refusal restored (1 of 1: the run test reads that evolve takes the modal weight, not more).
The test file is added to run_tests.py's SLOW (the 3-yr run takes 150 to 200 s alone).
Suite with steps 1 to 4: 791 passed, 0 failed (311 s, 4 workers).

### The light Y in evolve (y_evolve.py, .out; 3 steps of 1 yr, width "dynamic", no floor; pasted)
      base level  faces' length  parts per step  wall      creek over banks 5-9 at 3 yr [m]          phi 5-9
      normal      "depth"        50, 2, 3        199.0 s   0.0315 -0.3947 -0.2984 -0.2228 -0.1682   0.9875 0 0 0 0
      normal      "exact"        53, 2, 2        154.4 s   0.0331 -0.3132 -0.2242 -0.1614 -0.1195   0.9845 0 0 0 0
      +0.5 m      "depth"        5, 8, 6          92.5 s   0.0373 0.0473 0.0769 0.2744 0.5983       0.9868 0.9777 0.9682 0.9866 0.9659
      +0.5 m      "exact"        7, 5, 2          53.1 s   0.0376 0.0469 0.0751 0.2817 0.594        0.9866 0.9738 0.9691 0.9938 0.9641
Measurement: from normal flow both run the 3 years (the proposal's lagged modal trial: 28, 3, 8 parts,
152.6 s, node 6 0.9942 m below its banks; here 0.39 and 0.31 m). From +0.5 m both run the 3 years (the
trial stalled in step 2), and at 3 yr the creek's nodes 5-9 are 0.04 to 0.60 m over their banks with
0.96 to 0.99 of the discharge on the floodplain: the creek's channel has nearly filled (the creek-head
filling AW deferred; not chased). Wall times ran beside other jobs on a loaded machine.

## Step 5: decision 4, a fitted weight with two flows always carries the split's weight (commit below)

In `_energy_rows_two`, `sw = split_weight == "fitted" or fit`: with friction_fit the rows are the split
weight's (S_bar with psi_h, psi_s on the lower node), whatever split_weight says; the mirrored floodplain
weight and its Jacobian terms are gone (with no fitted weight psi is the constant 1/2 and each row the
trapezoid, as before). The two-flow notes' decision 3 and the split-weight class comment are reframed; the
stability note (docs/note-stability-limit) gains a section on the two rows' modes, the in-bank length
(1 - Fr^2) h_K / (kappa S), and the modal weight.
Tests (3 cases): with fit 10/3 the rows at split_weight None equal those at "fitted", to the bit (the
light Y, perturbed); F_banks_fall at dx 100 and 200 m, two flows with the default fit: phi does not
alternate along the reach (fixed_cases.py's measure: no interior sign change of successive differences
both above 1e-6; the mirror gave 7 and 14). Bite: run on the source of the commit before (git archive
8bce7d2), 3 of 3 fail (bite.out, end).
Existing test whose reference moved: test_floodplain_relief.py::test_relief_zero_is_bit_identical_to_4143c3c,
its two-flow item (F_backwater, dx 1000 m, solve_flow's default fit 10/3): the solve moved from the
golden ref["two_F_backwater"] (the mirrored form) by up to 2.236e-02 m (node 19 of 20, the last). Its new
reference is tests/golden/two_F_backwater_split_weight.npz, written at this step; the divided items of
the test are unchanged and still read the 4143c3c golden. Shown to fail on the commit before (1 of 1).
Defaults (default_hash.py): "nofit" 0d582ceb4179f0a7236503d8e13b6d4e981de1b11dcdb59bbaf42a547176da82, the
base's; "asis" items (1), (2), (3a), (4) the base's, (3b) (two-flow solve_flow at fit 10/3) moved by this
decision (8e07508c... against 3f133793...). Suite before the golden was updated: 793 passed, 1 failed (that
test).

## At the end
Suite at 45818b3: 794 passed, 0 failed (303 s, 4 workers); at the base f3af61f 736 passed, 0 failed.

Open, for AW:
1. Decision 5 is built but not the default (`_fit_length = "exact"` switches it). As the default it moves 16
   tests (the floor stops acting at Fr_c >= 1; L_Fr0.95_high's outlet node 2.3 cm off the reference
   against 3.0 mm, while its interior nodes become exact and stop alternating); taken only without the
   floor it moves 8 that compare runs with and without the floor. With "depth" as the default, two flows
   with the modal weight are not the default divided channel in bank (they are with "exact", to 1e-10 m).
2. The double solution at +0.5 m on the light Y: pinned by a test, not chosen between.
3. With the modal weight on in evolve, the faces take the divided channel's fitted weight (proposal).
4. The light Y from +0.5 m now runs 3 years under the modal weight, with the creek's channel nearly filled
   (phi 0.96 to 0.99 at nodes 5-9): the creek-head filling AW deferred.
5. Proposals of this build, each one sentence above: lam_h (10/3) / kappa as the depth length; 50 passes at
   most; over the banks the divided X with the channel's Froude number and h_K / h held at the bank top;
   X = 0 at Fr_c >= 1; the alternation measures of the tests.

## The merge of feature/dynamic-width (8ad8417), at the coordinator's request

Merged (commit 2b65978): two flows with junction="level" (`_felt_two`) and the scaled form
(`_parts_two_scaled`), the floor per part (`_floor_two`, `_floor_floodplain_half`), the diffusion work.
How each conflict was resolved: the merge commit's message. The combinations with the modal weight:
- level junction: WORKS. The tributaries' last reaches keep their channel row (the fitted divided weight
  of node t and the felt section, as the outlet's reach to a level); the other reaches take the held Psi
  (masked to them). Under decision 4 a fitted weight carries the split's weight on those reaches too, so
  the refusal of split_weight="fitted" with the level junction is lifted (the refusal test of
  test_two_flow_level_scaled.py changed accordingly). Tests: the Jacobian at a level junction against
  central differences (light Y, +0.5 m; plain and scaled; split and modal) to 1e-6; the modal solve
  converges at normal flow, +0.5 and +1.0 m.
- scaled form: WORKS. The modal solve in the scaled form equals the plain form's to 1e-8 m (light Y,
  normal and +0.5 m, tol 1e-12); its Jacobian at held Psi to 1e-6.
- floor per part: REFUSED with the modal weight (ValueError naming depth_weight): Psi couples the two
  parts through P_h, and each part's floor is derived for a row with its own weight. Also refused with
  `_fit_length = "exact"` (the floor's fitted form is derived for h / (kappa S)). With a fitted weight and
  the floor the merged form stands (channel fitted, floodplain 1/2; decision 4 applies without the floor),
  so `_floor_floodplain_half` stays as that branch's check. Test: both refusals, and the floor per part
  as merged still solves.
- floodplain with relief: WORKS (relief 0.05 and 0.2 m on the light Y at +0.5 m: converges, Jacobian at
  held Psi to 1e-6).
Bites (bite.out, "merge"): `_modal_jacobian` without Psi's cross terms, 5 of 5; `_check_two` without the
two refusals, 1 of 1.
Suite at the merge with these tests: 1027 passed, 0 failed (364 s, 4 workers).
Defaults against 8ad8417 (default_hash.py): "nofit" 0d582ceb4179f0a7236503d8e13b6d4e981de1b11dcdb59bbaf42a547176da82
on both; "asis" items (1), (2), (3a), (4) equal on both, (3b) (two flows at fit 10/3) 8e07508c... against
8ad8417's 3f133793..., the move of decision 4 (step 5), as before the merge.

## Decision 5 taken (2026-12-08, feature/floor-exact-length)
AW chose option b: the floor derived again for the corrected length, then `_fit_length = "exact"` made
the default. Done on feature/floor-exact-length: docs/analysis-floor-exact/NOTES.md (the derivation, psi = 1
at Fr_c >= 1 kept, the floor per part with the corrected length, and how each of the tests above moved).
