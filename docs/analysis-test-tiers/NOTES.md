STATUS: COMPLETE

# Test tiers: a fast default tier and a rarely run long tier

AW, 2026-12-08: "Do not run on all cores. Make the tests unit test like if
possible. You can have longer tests that are rarely run."

Branch feature/test-tiers (worktree ~/models/FluvTree-test-tiers), from
feature/dynamic-width at 06d2618. Tests and the runner only; src/ unchanged.

## Inputs

- `jobs-2026-12-08-main-session.tsv`, `durations-2026-12-08-main-session.txt`:
  the main session's per-job and per-test times (8 workers, machine under load).

## Budget (proposal)

A default-tier test takes under 5 s as the main session measured it (8
workers under load; about 1-2 s on a quiet machine), and the default tier as
a whole about a minute at 8 workers on a quiet machine. 52 tests were over
that line. Every one is in the table below.

## Before

`python tests/run_tests.py` (then: every test), 8 workers, quiet machine
(load about 1), OPENBLAS_NUM_THREADS=1, 2026-12-08 04:20:
`all: 1109 passed, 0 failed, ... in 245 s (82 files, 199 jobs, 8 workers)`;
sum of job times 1568 s (`before-jobs.tsv`, `before-run.txt`). Longest job
231 s (test_the_light_y_evolves_three_years_from_normal_flow).

(The main session's 3,421 s of job time under load was probably raised by
OpenBLAS starting a thread per core in each of the 8 workers; the runner now
sets one thread per worker.)

## After

Quiet machine, 8 workers, one BLAS thread each, 2026-12-08:

- default tier (`python tests/run_tests.py`): `1099 passed ... in 70 s (82
  files, 87 jobs)`, sum of job times 513 s (`after-default-run.txt`,
  `after-default-jobs.tsv`); 66 s with every file one job. The sum over 8 is
  64 s: the tier is now bound by its total work, not by one test.
- both tiers (`--all`): `1139 passed, 0 failed ... in 261 s (82 files, 127
  jobs)`, sum of job times 1,719 s (`after-all-run.txt`, `after-all-jobs.tsv`).
  The long tier's 40 tests set that time: the light Y's three-year evolve
  alone takes 261 s.
- counts: 1,109 tests before; 1,139 now = 1,099 default + 40 long (30 new
  unit-like tests or parameters). Rewritten (c, a unit-like test added and the
  whole run kept in the long tier): 25 tests (15 rows; the four tests of the
  off_runs fixture among them); moved alone (b): 15 (13 rows);
  left in the default tier over the line: the Jacobian checks and
  test_held_channel_fills (below). No test deleted; no tolerance loosened (the
  changed ones are named in their rows).

## Bites

`bites/bite.py <module>` runs each rewritten test as it stands, then with the
mechanism patched out in the process (src/ untouched), then restored; the
`.out` beside each module is its output. "where" in the table: (1) the
quantity the code touches, (2) the quantity the test reads, (3) the same
object or not.

## Tests over budget

Times: the main session's (under load) -> the new unit-like test's (quiet).
a = rewritten unit-like, b = to the long tier, c = both.

| test | s | what it checks | a/b/c | new test, s | bite | where |
|---|---|---|---|---|---|---|
| test_dynamic_against_base::test_steady_state_is_the_one_computed_apart_from_the_solver [gravel-0.5-0.001], [gravel-2.0-0.0001] | 172, 6 | spin-up to steady state; slope, width, bank height = steady state from width law + transport law alone; bankfull | c | test_the_steady_state_computed_apart_is_where_a_step_leaves_the_river (4 params), 0.1 each | width root x(1+1e-5): 4/4 fail; channel load across faces x(1+1e-4): 4/4 fail | (1) the step's residual system (width equation, sediment balances, energy rows); (2) the state the step solves for, started at the steady state computed apart; (3) same: the step's output. Same tolerances (rtol 1e-6). Not checked in default tier: that a spin-up converges there (long tier). |
| test_dynamic_against_base::test_steady_state_approaches_the_base_models... [gravel-2.0] | 74 | the steady state closes on the base model's as k_w grows, < 0.2 % at the fastest | c | test_the_steady_states_a_step_holds_approach_the_base_models... (2 params), 0.2-0.4 | width root x(1+3e-3): 2/2 fail | as above; same assertions |
| test_evolving_channel::test_each_step_conserves_bed_material [x0.5, both Xi] | 63, 65 | four steps of 250 yr each conserve bed material, summed over the parts each was taken in | c | test_a_step_in_parts_conserves_bed_material (4 params), 0.2-1.3 | what arrives at every cell x(1+1e-5): 4/4 fail | (1) the whole-cell sediment balance rows, which telescope; (2) stored volume change against parts x (supply - outflow); (3) not the same object, but related by the identity the balance makes (the original's design, kept). Changed: 21 nodes, one step of 50 yr (in 3 parts when incising: the parts path kept); width change > 15 % in one step (was > 20 % over four). Same budget tolerances. |
| test_evolving_channel::test_full_exchange_and_fast_widening_follow_the_self_formed_solver [0.5] | 166 | Xi = 1, fast widening: the valley floor follows FiniteVolumeSolver within 0.05 m; nearer on finer cells | b | - | - | the [2.0] case (0.9 s) stays in the default tier and checks the same mechanism, aggrading; the incising case is slow because its steps are halved many times (11 parts for a step of 250 yr). |
| test_evolving_channel::test_the_relaxed_width_approaches_the_laws_rate_as_the_step_shrinks | 41 | the width relaxation is of first order in the step: rate within 4 % of the law's at T_w / 60 | c | ..._unit, 2.6 | each trial step's change of width x1.2: fails (rate off by 24 %) | (1) the width relaxation (`_width`); (2) the mid cell's width over steps; (3) same. Changed: steps to 0.5 yr (was 0.6), final width from 15 steps of 1 yr (was 150 of 0.1 yr): rates differ by 3e-6; same tolerances. Over the 2 s budget: the floor is the 30 steps at T_w / 60 that the assertion needs. |
| test_evolving_channel::test_a_filling_channel_is_erased_and_the_run_goes_on | 13 | a channel that fills is erased (bank exactly zero), steps conserve, the run goes on | b | - | - | erasure and forming conserving bed material is checked from a hand-set state by test_forming_and_erasing_a_channel_conserve_bed_material (default tier, erasure by width). A head cell set nearly full by hand still took 10-13 parts and 2-5 s for one step: no cheaper form found. |
| test_dynamic_runs::test_a_filling_river_runs_on_through_the_loss_of_its_head_channel | 121 | 12 years: head channel erased, the next later; budget; parts; a record (15.5551 m) | b | - | - | an integration run with a record of what the code gave; the erasure's conservation has its unit-like test (test_forming_and_erasing_a_channel_conserve_bed_material). |
| test_dynamic_runs::test_a_sand_channel_that_widens_to_its_valley_becomes_the_valley_floor | 98 | five times the supply: the head widens to its valley and is erased; budget | b | - | - | same unit-like cover (erasure by width, from a hand-set state). |
| test_dynamic_runs::test_a_cell_with_no_channel_is_one_layer_whatever_width_it_carries | 31 | residual of the whole system the same whatever width label a closed cell carries | c | ..._unit, 0.14 | faces built as if no cell were closed: fails (3 rows differ by up to 2.2 m) | (1) the faces and width rows at a closed cell; (2) the residual of every row; (3) same object. Changed: the head cell closed by hand as the solver erases one (as `_twin_tributaries_one_without_a_channel` of test_dynamic_confluence does) in place of two years of filling. Same tolerances (atol 1e-13). |
| test_dynamic_runs::test_the_sand_river_takes_a_doubled_supply_a_step_at_a_time | 8.8 | 40 years in one part each; budget; a record (5.3827 m) | b | - | - | a record of a run; the step-in-one-part property on the sand river is checked by test_fast_banks_do_not_shorten_the_step (default tier). |
| test_dynamic_confluence::test_two_segments_in_series_are_the_river_they_make [3 params] | 62-81 | after 2-20 steps, two segments joined one to one = one segment (state, parts, erasures); stretched junction differs | c | test_two_segments_in_series_are_the_system_of_the_river_they_make (3 params), 0.3 | channel load across the junction faces x(1+1e-9): 3/3 fail | (1) the system at the junction (faces, widths, rows); (2) residual, widths and Jacobian at one state off the solution; (3) same object. Stronger in one way (bit for bit, where the original allowed 1e-12), weaker in another: no run, so the same parts and the same erasure (gravel case) are the long test's alone. |
| test_dynamic_confluence::test_a_tributary_with_no_channel_at_the_junction_cuts_one_again [31-40], [3-200] | 170, 53 | channels form again in stripped tributary cells; budget; loads sum at the junction | b | - | - | a run of 40-200 steps by design (channels forming over time). The loads summing at a junction: test_a_confluence_at_its_steady_state_stays_there (default); forming conserving: test_forming_and_erasing_a_channel_conserve_bed_material (default). |
| test_dynamic_confluence::test_a_confluence_with_a_doubled_supply_follows_the_base_model | 7.6 | 40 steps; follows FiniteVolumeSolver at a confluence within 0.15 m; budget | b | - | - | the one-reach comparisons with the base model stay in the default tier (test_dynamic_runs, < 1 s each); the confluence at its steady state and its series form are unit-like there. |
| test_depth_weight::test_the_light_y_evolves_three_years_from_normal_flow | 457 | three years of the light Beaver Y with the modal weight: depths finite and positive; phi at nodes 5-8 changes the sign of its steps at most once | b | - | - | the modal weight's non-alternation in the flow is checked by test_the_light_y_converges_from_the_solvers_start (default), its rows by the held-weight Jacobian tests. A one-step form was looked for (`y_one_step.py`, `.out`): after a step of 0.01 yr phi at 5-8 is monotone but near zero (would not bite); after one of 0.1 yr (4 parts, 15 s) phi at 5-8 is 0.84, 0, 0.34, 0.26, two changes of sign, which the long test's assertion would refuse. The long test passes on the state at three years, where the record (docs/analysis-depth-weight/y_evolve.out) has phi at 5-9 of 0.99, 0, 0, 0, 0: nearly no test of alternation. Raised for AW, not changed. |
| test_discharge_each_step: fixture off_runs (78 s setup) and its four tests (no change at no discharge; very small = none; conserved; water comes back) | 78 + 0-0.2 | a tributary switched off: its bed, floodplain and width held, the limits at Q = 0, the trunk runs on | c | the same four tests on the fixture parametrized: steps of 0.1 yr (default, 0.9 s setup) and 20 yr (long) | dbdt + 1e-9 m/s at dry nodes: fails; at 0 < Q < 1e-6: fails (widths 0.017 m apart); arriving x1.1: fails; arriving x(1+1e-5): does NOT fail (see right) | (1) the section's limits at Q = 0 and the width; (2) the tributary's state across steps; (3) same. Test bodies unchanged. The conservation test cannot see 1e-5 of the flux with either fixture as written: its tolerance is 1e-9 of the stored volume (6.0e8 m3, so 0.6 m3) against about 0.05 m3 of error in its step of 1e-3 yr (`bites/discharge_each_step_tolerance.out`). Not changed; raised. |
| test_discharge_each_step::test_the_evolving_channel_takes_a_doubled_discharge_as_a_solver_set_up_with_it | 81 | a continuing solver = one set up from the state on the network, after the discharge doubles | c | [after_0.1yr], 0.4 ([after_50yr] long) | continuing solver's depth x1.001 from its second step (a state the network does not carry): fails | (1) what the solver carries between steps against the network's fields; (2) beds and widths of the two solvers; (3) same. Changed: the two steps after the doubling are of 0.1 yr (bed moves 0.21 m, > 0.01 asserted). Side finding: two steps of 0.5 yr after the doubling took 37 s (the second in 10 parts), more than two of 50 yr (17 s). |
| test_scaled_hydraulics::test_at_no_discharge_the_energy_row_is_depth_zero_and_the_step_is_the_plain_one | 86 | at no discharge: energy row h = 0, Jacobian row the identity, the dry tributary unchanged, scaled = plain to 1e-10 | c | [off_0.01yr], 0.4 ([off_20yr] long) | dbdt + 1e-9 m/s at dry nodes: fails; scaled form's friction slope x(1+1e-8): fails (3.9e-10 > 1e-10) | (1) the dry rows and the scaled hydraulics in a step; (2) rows, Jacobian, states, plain against scaled; (3) same. Changed: the step after the switch is 0.01 yr (one part; 0.1 yr took 2 parts and 2.4 s, 20 yr many). Same tolerances. |
| test_flow_after_edit::test_a_solve_after_a_channel_is_cut_starts_from_a_flow_that_holds | 47 | over 40 steps, every solve after a cutting starts from a flow that holds (1e-8 m); without the flow solve it does not | b | - | - | its mechanism, the flow solved alone being the energy block of the system and solved to 1e-8 m, is the unit-like test_the_flow_alone_is_the_energy_block_of_the_system_and_is_solved_to_tolerance (default tier, from a hand-set state); the long test needs cuttings, which come only with steps. |
| test_mixed_regime_flow::test_jacobian_with_the_fitted_weight | 40 | Jacobian of the coupled system with the fitted weight against central differences (< 2e-5), and off without the weight's derivative (> 2e-4) | c | ..._on_26_nodes, 1.9 | the weight's derivative left out: fails (1.4e-2); also its own second half | (1) the Jacobian's weight terms; (2) Jacobian against differences of the residual; (3) same. Changed: 26 nodes in place of 101 (4-km cells); measured 3.7e-7 against 3.1e-6 on 101. Same tolerances. 21 nodes gave 1.5e-5 (near the tolerance), 11 nodes 1.4e-4 without the derivative (would not bite): not used. |
| test_floodplain_relief::test_relief_zero_is_bit_identical_to_4143c3c | 33 | golden: start, two years of the gravel river, and the flow solves of F_backwater, bit for bit against stored arrays | c | test_relief_zero_starts_and_solves_the_flow_bit_identical_to_4143c3c, 0.3 | plain friction slope x(1+1e-12): fails | (1) the start and the flow solve; (2) the arrays they produce against the same stored arrays; (3) same. A subset of the golden's own assertions (no new reference); the two-year run (first year in 7 parts, 8.6 s quiet) stays in the long tier. |
| test_dynamic_guard::test_evolving_channel_solver_does_not_call_the_equilibrium_relation | 32 | no call of the closure's equilibrium relation during a run | c | ..._in_a_step, 0.4 | the width equation asking the closure for its width: fails | (1) the calls the step makes; (2) the call itself (a raising closure); (3) same. Changed: one step of a year (one part) in place of two of 10 yr (6 and 2 parts); the halving path is checked in the long tier alone. |
| test_gravel_width_modes::test_capped_gravel_switches_regime_where_the_channel_meets_the_walls, ::test_valley_gravel_is_wall_bound_and_carries_its_supply | 22, 15 | DiffusionSolver width modes: after 40 steps of 500 yr, each face's regime and slope are those predicted from the closure alone; every step's budget closes | c | ..._at_the_predicted_slopes_... (2 tests), 0.01 each | the face transport law x(1+1e-4): 2/2 fail | (1) the face fluxes and regimes in the solve; (2) face slopes and regimes after two steps started on the predicted slopes, and each step's budget; (3) same. Same tolerances. The start's slopes are solved to xtol 1e-18 (`_predicted` takes xtol, default unchanged at brentq's 2e-12): at 2e-12 the start's flux is off by 1.6e-9 of itself, more than the budget's tolerance (1e-9), which the solver's own tolerance (1e-8 m) then leaves unmet. Not checked in the default tier: that the run from the steeper start gets there. |
| test_golden_sobekre::test_bed_at_fixed_width_matches_stored_sobekre [caseA], [caseB], [case0] | 19, 19, 8.5 | golden: FiniteVolumeSolver's bed against stored D-Flow FM (SOBEK-RE) beds at 1, 5, 20, 50 yr (1,000 steps of 0.05 yr) | c | ..._after_a_year (3 cases), 0.05-0.2 | capacity below every node x1.05: 3/3 fail (x1.01: case0 and caseA fail, caseB passes: its tolerance at 1 yr is 5 cm) | (1) the bed change of the solve; (2) the bed at 1 yr against the stored bed at 1 yr; (3) same. A subset of the golden's own assertions (first stored time, its own tolerance); no new reference. |
| test_fixed_channel_flow::test_the_floor_holds_in_both_ranges_of_a_section_with_a_floodplain | 7.9 | the energy floor holds the stability quantity at its margin in both ranges of depth of a section with a floodplain, and lowers the energy between them by one constant | c | ..._on_a_short_reach, 0.12 | section built as if no floor were set: fails (n = -3.59) | (1) the floor's lowering of the specific energy; (2) the stability quantity and energy at the head node; (3) same. Changed: a uniform reach of 100 m (20 nodes) in place of 20 km (4,000 nodes), of which the test reads the head node alone; the quantity differs by up to 5.2e-7 against margins of 1e-4 and more. The long test's body is now the helper `_floor_holds_in_both_ranges`, verbatim. |
| test_fixed_channel_flow::test_without_the_two_options_a_third_of_the_cases_are_lost | 14.5 | the suite bites: without the two options, at most 24 of the 36 cases reach one answer | b | - | - | a bite of the whole suite (36 cases x 2 solves); the per-case tests with the options stay in the default tier. |
| test_floor_per_part::test_in_bank_the_floor_per_part_is_the_divided_channels [S_Fr0.45_to_1.28-10.0-fit], [U_Fr1.3-10.0-fit] | 15, 5.9 | in bank, the floor per part gives the divided channel's depths, from two starts | b | - | - | already unit-like (two flow solves); slow by its 2,000-node reach. The same cases on 100-m cells, and on 10-m cells without the fit, stay in the default tier (12 of the 16). |
| test_floor_per_part::test_with_the_fit_the_floodplains_row_takes_one_half_under_the_floor | 10.1 | with the fit, the floodplain row's half weight under the floor lets both starts converge; mirrored, they do not | b | - | - | unit-like already (flow solves on F_break at 10-m cells, 5.5 s quiet); its rows are checked by the floor's Jacobian tests in the default tier. A shorter reach would change the case (F_break is not uniform): not tried. |
| gravel_river/test_transport_limited::test_cold_start_relaxes_to_grlp [symmetric_confluence] | 10.1 | a cold start relaxes to GRLP's stored steady state at a confluence | b | - | - | integration against a stored reference; [single_segment] (1.9 s) stays in the default tier. |

### Over the 5-s line (under load) and left in the default tier

Quiet single-process times (2026-12-08): test_scaled_hydraulics jacobian
[system] 5.3 s and [energy] 2.5 s; test_floodplain_relief jacobian with relief
3.5 s; test_junction_level jacobian at a junction 3.3 s; test_three_cell_face
jacobian 3.0 s; test_held_channel_fills 3.9 s (a short run to a filled channel, not a
Jacobian); and, under 2.5 s, the other
Jacobian checks of the list (depth weight, split weight, level scaled, floor per
part), golden SRLP (1.9 s each), mobile confluence held (2.4 s), common source
(1.2 s), the fading's flow solves (1.2-1.6 s), test_fast_banks_do_not_shorten_the_step
(0.4-2.2 s), the base-model comparisons of test_dynamic_runs (0.8-1.9 s) and
test_valley_gravel_below_the_threshold_of_motion_raises_and_keeps_the_bed (1.6 s).
The Jacobian checks are the suite's most direct unit tests (every column
against central differences); moving them would take the mechanism out of the
default tier, and the default tier meets its time without that. Proposal for
AW: check a set of columns (each kind of node: head, interior, junction,
outlet) rather than all, which would cut each to well under a second.

## Log

