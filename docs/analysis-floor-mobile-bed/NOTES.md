STATUS: COMPLETE

# The stability floor and the fitted friction weight on a mobile bed

Branch `feature/floor-mobile` (worktree `~/models/FluvTree-floor-mobile`), from 6b1a714 of
`feature/dynamic-width`. Options measured: `stability_floor=0.1` ("floor") and
`friction_fit=10/3` ("fit"), against the defaults (neither). Every run below states its command;
outputs are the `*_output.txt` files beside this note. Measurement first (A1 to A5), then what
was built (B), then the recommendation (C).

## A5. The two-range offset (measured 2026-12-05)

Command: `PYTHONPATH=src:tests:docs/analysis-two-bands python docs/analysis-floor-mobile-bed/two_range_offset.py`
(output `two_range_offset_output.txt`; fixed bed, flow alone, the section of
`analysis-two-bands/repro_middle_band.py`, flow at 1.07 hc between the two ranges of n < mu).

Pasted (columns in the script's header; dh_fl = largest |h(floor+fit) - h(fit)| [m]):

```
variant       dx setting    conv     dh_fl      at       err     err_m      at               D_range       mid
uniform       10 floor+fit  True  6.27e-14    6060    0.0055    0.0028   19990     0.09075   0.09075 2000/2000
H-falls       10 floor+fit  True  2.89e-05   19980    0.0054    0.0027   19990     0.07817   0.10497 2000/2000
H-rises       10 floor+fit  True  2.49e-05       0    0.0056    0.0028   19990     0.07818   0.10499 2000/2000
B-narrows     10 floor+fit  True  2.28e-05   19980    0.0055    0.0028   19990     0.07385   0.09075 2000/2000
H-step        10 floor+fit  True  5.17e-02   10000    0.1032    0.0517   10000     0.07817   0.10499 1999/2000
H-step       100 floor+fit  True  2.84e-03   10000    0.0057    0.0028   10000     0.00573   0.02056  200/200
B-step        10 floor+fit  True  3.07e-02   10000    0.0613    0.0307   10000     0.07383   0.09075 2000/2000
B-step       100 floor+fit  True  1.86e-03   10000    0.0037    0.0019   10000     0.00466   0.01442  200/200
b-step        10 floor+fit  True  1.74e-02   10000    0.0673    0.0368   10000     0.09075   0.10039 2000/2000
b-step       100 floor+fit  True  3.25e-05   10000    0.0782    0.0428   10000     0.01442   0.01459  200/200
```
(the "fit" rows, all with dh_fl 0, are in the output file.)

Measurement: where the section changes gradually (bank height 1.25 to 1.15 hc, or valley 5000 to
3000 m, over 20 km), D varies by 0.017 to 0.027 m along the reach and the depths move by at most
2.9e-5 m. Where the section changes in a step (between two nodes), the depth at the node above the
step moves by 0.052 m (bank height, 10-m nodes; 10 % of the depth), 0.031 m (valley), 0.017 m
(channel 100 to 97 m), and by 0.0028 / 0.0019 / 3e-5 m on 100-m nodes. Every solve converges, with
and without the floor.

Interpretation (hypothesis): a gradual change of D acts as a change of bed slope of dD/dx
(1e-6 here), which normal flow absorbs; a step acts as a step in the bed of size Delta D, felt over
a backwater length. D is smaller on 100-m nodes because the fitted term (psi - 1/2) L s raises n
there and narrows the upper range.

## A3. Jacobian with the floor acting on a mobile bed (measured 2026-12-05)

Command: `PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/jacobian.py`
(output `jacobian_output.txt`; cases in `steep_cases.py`: 10-m nodes, Froude 1.3 held width and
1.37 cobble with the width on its law; "floored" = nodes whose depth lies where n < mu).

```
case          form    floor    floored       miss     e_miss      e_rel  where
held-uniform  plain   0.1      50/50     2.77e-07   9.11e-07   2.05e-06  E row 24, col h 25
held-uniform  plain   None      0/50     2.77e-07   2.25e-07   2.99e-07  E row 37, col h 38
held-break    plain   0.1      25/50     2.84e-07   9.12e-07   2.11e-06  E row 24, col h 25
held-jump     plain   0.1      25/50     2.77e-07   1.11e-06   1.43e-06  E row 8, col h 9
dyn-uniform   plain   0.1      50/50     5.53e-06   4.21e-06   3.96e-05  E row 0, col h 0
dyn-uniform   plain   None      0/50     5.53e-06   5.06e-06   2.33e-03  E row 0, col h 0
dyn-jump      plain   0.1      25/50     6.56e-06   4.20e-04   1.25e-03  E row 40, col h 40
dyn-jump      plain   None      0/50     6.56e-06   7.13e-05   6.91e-03  E row 40, col h 40
```
(scaled rows equal to these to the digits shown; all 20 rows in the output file.)

Measurement: with the floor acting at every node (held-uniform, dyn-uniform) or at half of them, the
largest miss over the whole Jacobian is the same as without the floor (2.8e-7, 5.5e-6, 6.6e-6 of the
largest entry), held width and width on its law, plain and scaled. In the energy rows alone the
miss rises from 2e-7 to 1e-6 (held) and, in dyn-jump, from 7.1e-5 to 4.2e-4 at node 40.

dyn-jump node 40 looked at (command in this note's history, by hand): the central difference of
that entry depends on its own step (h column: 0.3052, 0.3264, 0.3295, 0.3293 at steps 1e-4, 1e-5,
1e-6, 1e-7 of h; the Jacobian has 0.3291): the miss is the check's truncation, not the
Jacobian's. Nothing to build for the Jacobian.

Side measurement there, which matters for A5: node 40 is bankfull (h = H = 2.9437 m, width
73.5 m, in-bank Froude 0.86, valley 1840 m). The ranges of n < mu are 0.428-2.757 m and
2.944-3.337 m (just above the banks), D at the node's depth is 0.552 m, and the energy row's
derivative with respect to the floodplain elevation z_f is 0.739 with the floor and 0.001 without
(the D of the range above the banks moves with the bank height: D 0.553568, 0.552233, 0.550765 m at
H - 2 mm, H, H + 2 mm).

## A1. Cost of the options on a mobile bed, before any change (measured 2026-12-05)

Command: `PYTHONPATH=src:tests python docs/analysis-floor-mobile-bed/cost.py` (output
`cost_before_output.txt`, solver at 6b1a714; run while the machine carried a load average of 40 to 70
from three agents: wall times are inflated and noisy; the counts and the share are not).

```
run              opt       wall    table  share  builds   calls newton    sys   jac  b/jac  parts  done  note
gravel-dyn       none      1.03     0.00  0.000       0       0     33     78    43   0.00     10 10/10
gravel-dyn       floor     5.78     4.90  0.848     141     194     33     78    43   3.28     10 10/10
gravel-dyn       fit       0.64     0.00  0.000       0       0     33     76    43   0.00     10 10/10
gravel-dyn       both      4.46     3.79  0.849     139     192     33     76    43   3.23     10 10/10
gravel-held      none      0.19     0.00  0.000       0       0     33     77    43   0.00     10 10/10
gravel-held      floor     3.35     3.08  0.917      87     193     33     77    43   2.02     10 10/10
gravel-held      both      4.90     4.50  0.920      93     203     35     83    45   2.07     10 10/10
sand-dyn         none      9.41     0.00  0.000       0       0    185    776   199   0.00     12 10/10
sand-dyn         floor    67.15    50.79  0.756     999    1219    185    776   199   5.02     12 10/10
sand-dyn         fit      17.22     0.00  0.000       0       0    160    785   176   0.00     13 10/10
sand-dyn         both    104.70    82.98  0.793     987    1167    160    785   176   5.61     13 10/10
sand-held        none      0.55     0.00  0.000       0       0     51    124    61   0.00     10 10/10
sand-held        both     13.73    12.58  0.916     134     276     51    124    61   2.20     10 10/10
Y                none     10.56     0.00  0.000       0       0     91    342   100   0.00      8  5/5
Y                floor   106.62    91.68  0.860     456     557     91    342   100   4.56      8  5/5
Y                fit      13.89     0.00  0.000       0       0     58    158    63   0.00      5  5/5
Y                both     58.04    45.53  0.784     231     304     58    158    63   3.67      5  5/5
```
(no steep row was printed: its first run, steep-held-1000 under the defaults, the incision at Froude
1.37 that stalls under the defaults (tests/test_mixed_regime_flow.py), did not end one step in 3 h 50
min and was stopped; the steep cases' cost is measured in `fine_cost.py` and A4 instead.)

Measurement: with the floor, 76 to 93 % of the wall time is spent building its table; 2.0 to 2.2
tables are built per Jacobian at a held width and 3.2 to 5.6 with the width on its law (one for
the state, one for each of the two columns of `_section_with_partials` whose bank height or width
differs, one per trial state of the line search). The cache (one key) is hit in 27 to 55 % of the
calls. Newton iterations and parts are unchanged by the floor; the fitted weight changes them a
little (Y: 91 to 58 iterations, 8 to 5 parts). Every run completes.

Why a build is dear (`table_check_output.txt`, the solver's own build timed, median of 5, under the
same load): 70 to 560 ms for 50 to 101 nodes. A build calls the section's hydraulics 830 times for one
range of n < mu and 1142 for two (counted in tests/test_floor_on_a_mobile_bed.py): 482 for the scan of
241 depths, 120 per range for 60 bisection steps, 36 per bound for the quadrature; each call is one
small array, so the time is Python's overhead, not arithmetic.

## B1. The table taken depth by depth no more (built 2026-12-05, commit 3dc3b05)

Choice: of the ways listed in the brief, the one that cannot change a value: the same arithmetic,
taken as one array per stage (the 241 depths of the scan as a (241, nodes) array; all ranges of the
bisection together; the 16 quadrature points together, summed in the same order), and the
bisection stopped where no bound can move (no midpoint strictly between them: what further steps
do there is nothing, or a collapse of hi onto lo that `0.5 (lo + hi)` cannot see). Not done: a
cheap bound to skip nodes, reuse of the last bounds as the bracket, a table in eta, analytic bounds:
each changes which ranges are found or the bits of the edges, and the one above made them
unnecessary for now.

Values: `table_vs_commit.py` (output `table_vs_commit_output.txt`): 48 states (six solvers, fit 10/3
and none, plain and scaled, at the start and moved by 1e-7 as in a Jacobian column): edges, E, D,
unstable and `_floor_drop` at three depths equal to the bit in all 48 ("states not equal to the bit:
0"). Options off: `off_identity.py` (output `off_identity_output.txt`): gravel-dyn, sand-dyn, Y and
held-jump runs equal to the bit against 6b1a714.

Calls of the hydraulics per build: 830 -> 104 (one range), 1142 -> 104 (two ranges); `_floor_drop`
32 -> 2. Time of one build summed over the 47 timed states (table_vs_commit, median of 5 each, under
load): 8432 ms -> 1531 ms (5.5 times).

Tests: tests/test_floor_on_a_mobile_bed.py (6): the calls of one build (< 150) and the table equal
to the bit to the same arithmetic taken by rows (the old build, written out in the test); the calls
of `_floor_drop` (<= 2) and its D equal to the bit to the quadrature point by point. Shown to bite:
with the change reversed in the working tree (`git apply -R` of the patch), all 6 fail ("assert 830
< 150", "assert 1142 < 150", "assert 32 <= 2"); restored and compared to the saved file with cmp.
Full suite: 649 passed, 0 failed.

## A1 after B1: cost in one sitting (measured 2026-12-05, 05:30 to 06:00)

Commands (run side by side, under the same load of about 50):
`OPTS=floor,both TABLE=old ... cost.py gravel-dyn gravel-held sand-dyn sand-held Y` (old table bound
to the solver; `cost_old_table_output.txt`), the same without TABLE (`cost_after_output.txt`), and
`OPTS=none,fit` (`cost_after_none_fit_output.txt`). Counts (builds, Newton iterations, parts) are
the same in old and new, as the values are.

| run | opt | wall none | wall old table | wall new table | table old [s] | table new [s] |
|---|---|---|---|---|---|---|
| gravel-dyn | floor | 3.76 | 44.43 | 15.09 | 37.79 | 10.16 |
| gravel-dyn | both | (fit 4.40) | 29.09 | 10.58 | 24.97 | 5.62 |
| gravel-held | floor | 1.18 | 16.85 | 8.10 | 15.36 | 6.53 |
| gravel-held | both | (fit 1.60) | 17.46 | 5.75 | 15.95 | 3.93 |
| sand-dyn | floor | 58.81 | 188.43 | 103.07 | 141.46 | 52.23 |
| sand-dyn | both | (fit 33.83) | 165.79 | 66.46 | 132.04 | 29.63 |
| sand-held | floor | 2.32 | 18.56 | 7.90 | 17.16 | 6.29 |
| sand-held | both | (fit 2.63) | 18.96 | 3.92 | 17.44 | 2.74 |
| Y | floor | 20.37 | (not reached) | 46.67 | | 30.68 |
| Y | both | (fit 13.28) | (not reached) | 21.12 | | 9.57 |

Measurement: the table's time falls 2.7 to 6.4 times; with both options a run now costs 1.0 to 4.9
times the defaults' wall time (gravel-dyn 10.6 against 3.8 s; gravel-held 5.8 against 1.2; sand-dyn
66.5 against 58.8; sand-held 3.9 against 2.3; Y 21.1 against 20.4), where it cost 4 to 25 times. The
table is still 45 to 81 % of the wall time with the floor.

## B1, a dead end recorded: Illinois in place of bisection

`table_fast.floor_table_illinois` (regula falsi, Illinois form, bracket kept, to 1e-14 of the bound):
9 to 24 steps in place of about 47; output `illinois_trial_output.txt`. Edges move by up to 1.1e-11
of themselves, E by 4.3e-11 m, D by 7e-12 m (D is insensitive to an edge to first order: its
integrand is zero there). Time of a build falls by 1.0 to 2.9 times; in the runs with the fitted
weight (gravel, sand) there is no range of n < mu and no bisection at all, and the scan is the cost.
Not built: it moves values beyond the bit for a gain the scan caps.

## A2. The mobile-bed tests with the options as the constructor's defaults

Command: `python docs/analysis-floor-mobile-bed/suite.py both 6 1800` (then `fit`, `floor`), with
`options_plugin.py` here (it sets `stability_floor=0.1`, `friction_fit=10/3` where a test gives
neither; the source's defaults are not changed). 214 tests of the subsets "dynamic" and
"fixed-width". Outputs: `suite_both.tsv` (first pass, without the assertion line, in
`suite_both_first_pass.tsv`), `suite_fit.tsv`, `suite_floor.tsv`. NOTE: the first pass of "both" ran
partly on 6b1a714 and partly on 3dc3b05 (each test is its own process; the source changed under it at
05:00); the two give the same values to the bit (B1), only times differ.

Gravel fill case (`fill_case.py`; outputs `fill_<law>_<set>_output.txt`; the supply set on the
solver's private `_supply` as the recorded `fill_trial.py` does, for comparison with its record):

```
wilcock_crowe; none: 60 yr in 415 s; parts 72; failed solves 12 (5 yr: 4, 10 yr: 4, 20 yr: 12, 40 yr: 12); closings 2; head floodplain 518.1548 m; accepted unconverged 0
wilcock_crowe; floor: 60 yr in 477 s; parts 64; failed solves 5 (5 yr: 4, 10 yr: 4, 20 yr: 5, 40 yr: 5); closings 2; head floodplain 518.0919 m; accepted unconverged 0
wilcock_crowe; fit: 60 yr in 353 s; parts 71; failed solves 12 (5 yr: 5, 10 yr: 5, 20 yr: 5, 40 yr: 12); closings 2; head floodplain 519.5742 m; accepted unconverged 0
wilcock_crowe; both: 60 yr in 551 s; parts 71; failed solves 12 (5 yr: 5, 10 yr: 5, 20 yr: 5, 40 yr: 12); closings 2; head floodplain 519.5742 m; accepted unconverged 0
wong_parker_tapered; floor: 19 yr in 1945 s; parts 48; failed solves 30 (5 yr: 6, 10 yr: 6); closings 10; head floodplain 525.0133 m; accepted unconverged 0
wong_parker_tapered; none: 20 yr in 1003 s; parts 57; failed solves 36 (5 yr: 12, 10 yr: 12, 20 yr: 36); closings 13; head floodplain 524.8639 m; accepted unconverged 0
wong_parker_tapered; fit: 20 yr in 439 s; parts 49; failed solves 24 (5 yr: 6, 10 yr: 17, 20 yr: 24); closings 3; head floodplain 528.2791 m; accepted unconverged 0
wong_parker_tapered; both: 20 yr in 682 s; parts 49; failed solves 24 (5 yr: 6, 10 yr: 17, 20 yr: 24); closings 3; head floodplain 528.2791 m; accepted unconverged 0
```
The defaults and "fit" reproduce the record (`analysis-partial-inertia/fill_fitted_weight_output.txt`:
36 / 12 failed, heads 524.8639 / 518.1548 and 528.2791 / 519.5742 m). "both" equals "fit" to the
digits shown: on 1-km cells with the fitted weight the floor does not act in this case. The floor
alone (psi = 1/2) halves the failed solves of Wilcock and Crowe (12 to 5) and moves the head by
0.06 m; under tapered Wong and Parker it reached 19 yr in its 1200-s budget (checked once a year)
with 30 failed solves (the defaults: 36 at 20 yr) and 10 closings (13). The head's distance from the refined answer (about 509.4 m at 20 yr, record) is the open
item of the fitted weight on this case, unchanged here.

## A5, a trial: the offset anchored at the bank height (not in the solver)

The floored E - D has slope max(n, mu) for any D that differs from the solver's by a constant per
node; the solver takes D = 0 above every range of n < mu. `anchor.py` here takes D(h) - D(H) instead
(zero at the bank height; a wrapper of `_floor_drop`, so the outlet's level follows).

Command: `ANCHOR=1 PYTHONPATH=src:tests:docs/analysis-two-bands:docs/analysis-floor-mobile-bed python
docs/analysis-floor-mobile-bed/two_range_offset.py` (output `two_range_offset_anchored_output.txt`):
every "anchored" row has dh_fl of 0 or 7.7e-10 m (H-step on 10-m nodes: 0.0517 m with the solver's
floor), D 0 at every node, and the same error against the reference as without the floor.

Its cost, measured: the fixed-channel tests with the anchored floor (`-p anchor`, a plugin in
`anchor.py`; output `anchor_fixed_channel_output.txt`): test_fixed_channel_flow.py 180 passed,
6 failed (the over-bank case F_banks_fall on 10-m nodes, in every floodplain form: flow over banks
that fall along the reach, where the anchored offset now differs from node to node);
test_mixed_regime_flow.py 9 passed; test_solve_flow.py 8 passed. The anchor moves the
non-canceling offset from in-bank flow between the ranges to over-bank flow above them. Not built:
which flows should carry the offset is AW's decision (proposal in C).

## A1 on fine nodes (measured 2026-12-05, solver at 3dc3b05)

Command: `PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/fine_cost.py 2000`
(output `fine_cost_output.txt`): the cobble reach of A4 (dyn-up-inc), 200 nodes 10 m apart, one step of 1 yr.

```
none  wall   131.28 table     0.00 share 0.000 builds 0 calls 0 newton 416 sys 3954 jac 431 parts 8 done 1/1
both  wall   685.19 table   557.89 share 0.814 builds 4299 calls 4716 newton 415 sys 3853 jac 430 parts 8 done 1/1
```
Measurement: on fine nodes the step takes 8 parts and 416 Newton iterations under either set; the line
search calls `_system` about nine times per iteration, and with the floor every call builds a table
(4299 builds, 130 ms each on 200 nodes): 5.2 times the defaults' wall time. A build of this table, by
call shape (200 nodes, three ranges): 2 calls on (241, 200) for the scan, 96 on (2, 200) for 48
bisection steps, 2 on (16, 3, 200) for the quadrature: the bisection's Python overhead is most of it.

## B1b. Regula falsi in the place of the bisection (built 2026-12-05)

What the fine case calls for: fewer sequential steps per bound. Each bound by regula falsi in its
Illinois form with the bracket kept (the scan's values at the bracket's ends are reused), to a bracket
of 1e-14 of its upper end: 9 to 24 steps in the place of about 48. The values move, within the noise
of n itself: n is a central difference over 1e-5 h, so it carries a rounding noise of about 1e-11 of
itself, and the sign change that bisection lands on is one point of that noise band. Measured on the
48 states of table_check (`illinois_trial_output.txt`, the prototype; then the source,
`table_vs_commit_illinois_output.txt`): bounds within 1.1e-11 of themselves, E within 4.3e-11 m, D
within 7e-12 m, which ranges have n < mu identical. Calls of the hydraulics per build: 104 -> 30 to 42.
Tolerance proposed and used by the test: bounds 1e-10 relative, E and D 1e-10 m.

### A2 results: which tests fail with the options as defaults, and why

Tallies over the 220 tests of "dynamic" and "fixed-width" (214 at the start, then the 6 to 8 of
tests/test_floor_on_a_mobile_bed.py): "both" 208 passed, 12 failed; "fit" 209 / 11; "floor" 216 / 4
(after reruns of rows written while the source was being edited: `suite_floor_first_pass.tsv`
holds those). The other 429 tests of the suite under "both" (`SCOPE=rest`, `suite_both_rest.tsv`):
425 passed, 4 failed. Five tests passed only on a rerun with a limit of 3600 s (four of
test_discharge_each_step.py with a tributary at no discharge, 2793 to 2881 s each under a load of
about 50; test_dynamic_against_base.py gravel-0.5, 694 s). Every failure, with the assertion:

| test | both | fit | floor | what it reads; why it fails |
|---|---|---|---|---|
| evolving_channel: full_exchange_..._self_formed_solver[2.0] | F | F | . | gap to the base model must fall by 15 % on cells half as long; with the fit the 1-km gap is already 0.0121 m (0.0117 m on 500 m; limit on 1 km 0.05 m): the expectation is the defaults' first-order face |
| evolving_channel: ...[0.5] | F | F | . | the same: 0.0243 m on 1 km, 0.0248 m on 500 m |
| dynamic_runs: a_filling_river_runs_on... | F | F | F | a pinned number of the defaults: head valley mean rises 17.154 m against 15.555 +- 1 % (both, fit); with the floor alone the count of quiet steps differs ([1, 2, 1, ...] against all 1) |
| dynamic_runs: a_cell_with_no_channel_is_one_layer... | . | . | F | the floor saw the width label of a cell with no channel: FIXED (B3, below) |
| dynamic_confluence: ..._cuts_one_again[3-200] | F | F | . | channels formed at the junction 2 against 3 (junction; another agent's) |
| flow_after_edit: a_solve_after_a_channel_is_cut... | F | F | . | channels formed 2 against 3 |
| junction_level: a_mobile_bed_with_the_level_rule... | F | F | . | its row written by hand has no fitted weight: 1.0e-3 against 1e-6 (junction; another agent's) |
| state_on_the_network: a_change_on_the_network_between_steps... | F | F | . | a pit dug between steps must stay within 1 % of its depth (0.002 m); it moves 0.0038 m |
| scaled_depth: results_at_ordinary_discharge... | F | F | F | bits pinned under the defaults |
| scaled_hydraulics: at_no_discharge_the_energy_row... | F | F | F->. | with the floor a 0 / 0 at depth zero in `_floor_drop`: FIXED (f906a78); with the fit an overflow in `exp` in `_width_relaxation` (width; another agent's function) |
| fixed_width_dynamic: supercritical_flow_is_told[0.02-True] | F | . | F | the warning of supercritical flow reads the floored E (`_supercritical`), which rises with depth where the floor acts: no warning |
| mixed_regime_flow: the_fading_lets_the_flow_solve_pass...[uniform], [steepens] | F | F | . | its "without the floor" half runs with the fit, which converges; and it asserts that the floored E rises with depth, true for psi = 1/2 only (with the fit n = d(E - D)/dh + (psi - 1/2) L s >= mu lets E - D fall) |
| fixed_channel_flow: the_floor_holds_... (2) (rest) | F | | | their "without the option" halves run with it |
| solve_flow: state_is_kept..., it_raises... (rest) | F | | | they read that the options of `evolve` are the defaults (None) |

Measurement and reading kept apart: of the failures, two were defects of the floor and are fixed
(B3); the junction tests are another agent's; the rest read the defaults themselves (pinned
numbers, the "without" half of a test, the options' values) or a result that moves (filling river
head +1.6 m; the pit; channels formed at an edit 2 against 3).

## B3. Two defects of the floor found by A2, fixed

1. **A cell with no banks: the floor followed the width label** (commit 0c8e65a). The scan for ranges
   of n < mu ran over 0.05 to 20 times the critical depth of the channel width b. A cell with no
   channel (bank height zero) is the valley at one depth, and b is a label: at the filling river's
   head after 2 yr (b = 6.2e-6 m, h = 0.1636 m, valley 500 m) the scan ran from 1,490 m upwards,
   found no range, and D was 0; with the label set to 490 m the range 0-0.1655 m was found and D was
   2.94e-5 m (the residual of the energy row moved by that; test_dynamic_runs'
   one-layer test failed under "floor"). The scan's scale is now min(hc(b), H + hc(B)), hc(B) the
   critical depth over the whole valley. Checked: the 48 states of table_check unchanged to the bit
   (`table_vs_commit_scale_output.txt`, "states not equal to the bit: 0"); the one-layer test passes
   with the floor on; test `test_a_cell_with_no_banks_has_one_floor_whatever_width_it_carries`
   (labels 1e-5 m, the channel's, 0.98 B: the floor acts at all and E and D are the same), shown to
   fail without the change ("under" all False at the label 1e-5 m).
   PROPOSAL (a choice of mine): that scale; another continuous one would do.
2. **A node with no discharge: 0 / 0 in `_floor_drop`** (commit f906a78). The 16 quadrature points
   were evaluated at every node, with a span of zero where the floor does not act; at a node with
   no discharge the depth is zero and n's central difference divided by a step of zero. Discarded
   values, but under `np.errstate(all="raise")` the step raised (test_scaled_hydraulics'
   no-discharge test with the floor on). Those points are now taken at 1 m; the values where the
   floor acts are unchanged to the bit. Test shown to fail (FloatingPointError) without it; the
   no-discharge test passes with the floor on (785 s, `-p options_plugin`, FLOOR_OPTIONS=floor).
   PROPOSAL: 1 m (any depth above zero).

With the fit alone the same no-discharge test fails by an overflow in `exp` in `_width_relaxation`
(another agent's function; reported, not touched).

## Checks at the final source (0c8e65a)

- Options off, against 6b1a714: `off_identity_output.txt`: gravel-dyn, sand-dyn, Y, held-jump equal to
  the bit in z_t, z_f, b, h.
- Jacobian (`jacobian_final_output.txt`, held-uniform and dyn-jump): misses as in A3 (2.77e-7 and
  6.56e-6 of the largest entry; energy rows 1.08e-6 and 4.20e-4, the latter the check's truncation).
- Full suite: 651 passed, 0 failed (`tests/run_tests.py all`, 611 s).

## Cost at the end (final sitting, solver at baf1db1, which 0c8e65a leaves unchanged on these runs)

Command: `OPTS=none,floor,both PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python
docs/analysis-floor-mobile-bed/cost.py gravel-dyn gravel-held sand-dyn sand-held Y` (output
`cost_after_illinois_output.txt`) and `fine_cost.py 2000` (`fine_cost_after_output.txt`).

| run | none [s] | floor [s] | both [s] | both / none | table share (both) |
|---|---|---|---|---|---|
| gravel-dyn | 2.11 | 7.12 | 5.05 | 2.4 | 0.53 |
| gravel-held | 0.99 | 4.64 | 4.11 | 4.2 | 0.66 |
| sand-dyn | 31.71 | 51.61 | 48.03 | 1.5 | 0.44 |
| sand-held | 1.69 | 6.71 | 5.31 | 3.1 | 0.68 |
| Y | 13.29 | 33.36 | 15.40 | 1.2 | 0.44 |
| fine, 200 nodes 10 m, 1 step | 64.56 | | 373.80 | 5.8 | 0.77 |

Before (same runs, `cost_before_output.txt`, another sitting): both / none 4.3, 25.8, 11.1, 25.0, 5.5;
fine 5.2 (685 / 131 s; 130 ms a build, now 74 ms). Builds per Jacobian unchanged (2.0 to 5.6): every
new state needs its table. What remains on fine nodes is one build per call of `_system` (about nine
per Newton iteration in the line search), each a scan of 241 depths of every node.

## A4. Mobile-bed runs through critical flow with long steps (measured 2026-12-05)

Command: `BUDGET=900 PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/critical_runs.py <case>`
(cases and columns in the script's header; reach 10 km, steps of 1 yr, NT 10). Outputs:
`critical_runs_output.txt` (all rows; the uniform and break cases ran at 3dc3b05 with a budget checked
after each step, the others again at 0c8e65a with a budget also inside a step).

The table is in `critical_runs_output.txt` (columns there). In short, with "ok" the steps done of 10:

| case | none 1000 / 100 / 10 m | both 1000 / 100 / 10 m |
|---|---|---|
| held-up-inc (Fr 1.3, supply 0.8) | 10 / 10 / 10, 0 failed solves | 10 / 10 / 10, 0 failed |
| held-up-agg (Fr 1.3, supply 1.25) | 10 / 10 / 10, 0 | 10 / 10 / 10, 0 |
| held-break (0.7 above 1.3) | 10 / 10 / 10, 0 | 10 / 10 / 10, 0 |
| held-jump (1.3 above 0.7, banks 1 m) | 0 / 0 / 0 | 0 / 0 / 0 |
| held-jump-deep (banks 30 m) | 0 / 0 / 5 (8779 failed) | 0 / 0 / 0 |
| dyn-up-inc (cobble, Fr 1.37, supply 0.8) | 10 / 10 / 10 (1, 3, 7 failed) | 10 / 10 / 10 (0, 3, 8 failed) |
| dyn-up-agg (supply 1.25) | 8 (time) / 10 / 0 | 6 / 0 / 0 |
| dyn-jump (0.04 above 0.01) | 3 (time) / 0 / 0 | 7 / 0 / 0 |

Measurement:
- Where both run every step (held uniform, held break, dyn-up-inc), the options change the bed by
  little: the head's change on 10-m nodes -18.0236 against -18.0120 m, 23.5049 against 23.4936 m,
  -31.6845 against -31.6603 m, -21.1050 against -21.0600 m. The agreement across cell sizes is the
  same (largest difference from the 10-m run on 1-km nodes 1.25 / 1.51 / 3.30 / 3.29 m with both,
  1.20 / 1.47 / 3.08 / 3.10 m without; 0.12 to 0.35 m on 100-m nodes either way). The defaults warn
  of supercritical flow at every step; with both, never. Every step there was one part, both ways,
  in the held cases.
- Against the finite-volume solver at normal flow on the same nodes (held uniform and break): 0.51 to
  0.65 m, the same with and without the options and at every cell size, against bed changes of 16 to
  46 m; on the 1-km incising run the difference grows from 0.449 m at the head to 0.584 m at the last
  node (printed by hand: `critical_runs.run('held-up-inc', 1000.0, 'none')`), the mark of the two
  models' base level (the evolving channel's thalweg one bank height below z_bl) and not of the
  options. On the break the comparison is not fair within a backwater length of the break (5.7 to
  34 m), which the 10-km reach dwarfs.
- Jumps (steep above mild) on a mobile bed do not run, with or without the options. With banks of
  1 m the held channel below the break fills (bank height 0) in 0.004 to 0.017 yr and the run stops
  (a held channel is not erased: the open question in FRAME). With banks of 30 m, both, 100-m nodes:
  after 41 parts (0.003 yr) the bed below the break is a node-to-node sawtooth (rises of 7.7, 14.7,
  18.5, 19.9, 7.7, 14.7 m in successive cells; ponds of Froude 0.01 between supercritical cells),
  and no shorter part converges. The supply there is 25 times what the mild reach carries.
- Aggrading cobble with the width on its law (dyn-up-agg): heads rise by 100 m and more in 6 to
  10 yr; the defaults complete 10 yr on 100-m nodes and both stop at year 0 there. NOT diagnosed.

## C. Recommendation (2026-12-05)

Measured for the decision:
1. Cost, after B1, B1b: with both options a mobile-bed run costs 1.2 to 4.2 times the defaults on
   1- to 2-km nodes (was 4 to 26), and 5.8 times on 10-m nodes where the floor acts (fine_cost:
   373.8 against 64.6 s for one step of 200 nodes), the table 44 to 77 % of it; zero-discharge
   network tests take about 10 times longer (2793 to 2881 s against the suite's whole 611 s).
2. Jacobian: exact with the floor acting, held width and width on its law, plain and scaled.
3. Tests: with both as defaults 12 of 220 mobile-bed tests and 4 of 429 others fail; none of the
   remaining failures is a defect of the floor or the fit (two were, both fixed); they read the
   defaults (pinned numbers; the "without" halves; the options' values), junction rows written by
   hand, or results that move (filling river head +1.6 m, a pit 0.0038 against 0.002 m, channels
   formed after an edit 2 against 3). The table of A2 lists each.
4. Accuracy and robustness: on the runs that complete, both options change beds by 0.01 to 0.05 m in
   20 to 30 m and silence the supercritical warning; the fill case's failed solves fall (36 to 24,
   tapered Wong and Parker; Wilcock and Crowe unchanged, 12) but its head moves away from the refined
   answer (528.28 against 524.86 m, refined about 509.4 at 20 yr: the open item of the fitted weight);
   the floor alone halves Wilcock and Crowe's failed solves (12 to 5) and leaves the head (518.09
   against 518.15 m). Jumps on a mobile bed run with neither. Aggrading cobble with its own width:
   worse with both (0 against 10 yr on 100-m nodes), not diagnosed.
5. The floor's own open item, larger on a mobile bed than on a fixed one: the offset D of a range of
   n < mu above the depth. At a bankfull node (most self-formed channels) the range just above the
   banks gives D = 0.55 m (A3, dyn-jump node 40) and makes the energy row move with the bank height
   (0.739 per meter against 0.001 without the floor); a step in the section between two nodes moves
   the depth by up to 0.052 m (10 % of it) on 10-m nodes (A5). Anchoring the offset at the bank
   height removes it in bank and moves it to flows over the banks (6 fixed-channel tests fail).

Recommendation (interpretation, for AW to decide):
- `stability_floor=0.1` is NOT yet ready to be the evolving channel's default: item 5 needs AW's
  decision on where the offset lives before mobile beds lean on it (bankfull nodes sit at the edge
  of the upper range), and the aggrading-cobble regression (item 4) is undiagnosed. Its cost is now
  acceptable on coarse nodes (1.2 to 4.2 times) and still high on fine ones (about 6 times).
- `friction_fit=10/3` is not ready either, for the reason that already held it back: the fill case's
  head (item 4). On the runs that complete it changes little and costs little (fit alone: 0.6 to 1.4
  times the defaults' wall time).
- If they were made defaults, these existing tests change (A2): 12 mobile-bed tests and 4 others,
  of which 10 need only their expectation restated (pinned numbers, halves that need the options
  off, the options' values), 3 move (filling river head, pit, channels after an edit), 2 are
  junction tests of another agent, and 1 is an overflow in `_width_relaxation` at no discharge with
  the fit (another agent's function).

Proposals (thresholds and choices of mine, each for AW to accept or change):
- Regula falsi to a bracket of 1e-14 of its upper end; the test's tolerances on the table 1e-10
  (relative for bounds, meters for E and D).
- The scan's scale min(hc(b), H + hc(B)).
- Discarded quadrature points taken at 1 m.
- Where the floor's offset lives (A5 and C5): at the top (now), at the bank height (anchor.py), or
  elsewhere; AW's decision.
- Whether `_supercritical` (the warning, and `_march`'s message) should read the raw specific energy
  rather than the floored one, now silenced by the floor.
- Measurement choices: the steep cases of `steep_cases.py` (held: b 100 m, banks 1 m, valley 300 m;
  dynamic: cobble D 0.3 m, Q 1,000 m3/s, k_w 4.88e-4 m/(Pa s), mild slope 0.01), supplies 0.8 and
  1.25, 10-km reaches, budgets of 600 and 900 s.

Not done: a table that skips nodes by a cheap bound, reuses the last bounds, or works in eta (the
scan of 241 depths is now most of a build on fine nodes and remains); the junction, small-discharge
and sediment-face findings (another agent's functions: the level rule's hand row, channels formed at
a junction, `_width_relaxation`'s overflow at no discharge with the fit, the sawtooth below a jump);
the aggrading-cobble regression with both; the anchor in the solver; the defaults (unchanged).


## The offset anchored at the bank height, built in the solver and taken out again (2026-12-05, main session)

AW chose "exact in bank". Built as `_floor_drop` = D from above less D at the bank height
(`anchor_at_bank_height.diff`, the trial of `anchor.py` in the solver). Full suite with it: 646
passed, 9 failed. Four of the nine read D itself and would only need restating. The other five are
flow over banks that fall or a valley that narrows on 10-m nodes: far error 0.069 to 0.085 against
a limit of 0.001 (F_banks_fall, four forms), 0.0026 (F_valley_narrows, debord).

Diagnosis (`anchor_diag.py`, output `anchor_diag_output.txt`; F_banks_fall, rough, 10 m): this
section has NO range of n < mu above its banks. Its one range is the channel's own, about critical
depth (0.238 to 0.476 m). Where the banks are above it (2 m to 0.725 m) D at the bank height is 0.
Where the banks fall into it (0.3 m), D at the bank height is 0.1878 m, and that is subtracted
from flow at 0.826 m, which stands above the range and had no offset. The anchor at the bank
height is therefore wrong where the banks are lower than the top of the channel's critical range:
it takes a critical range for a spill range.

Not committed in the solver. Open: an anchor that is exact in bank and does not do this. One
candidate, not built: D zero at the node's depth of the last step (a constant of the node during
the solve, so the floor's slope and the Jacobian stand), which makes the energy exact at a steady
state for whatever flow the node has.


## The offset anchored at the depth before: a trial in the solver (2026-12-05, main session; AW: "Do it")

`_floor_anchor_rule = "last"` (private, default None: the solver is as it was; full suite 665
passed with it off). D is made zero at `_floor_anchor`, the node's depth at the start of the part
(`_newton`); in a solve of the flow alone, at the depth of the solve before, the solve repeated
until the depths stand (`_flow_only`). All runs below with `-p anchor_last` (`anchor_last.py`) or
`ANCHOR=last`.

1. First form, the anchor at the depth itself wherever it lies
   (`anchor_last_fixed_channel_output.txt`): fixed-channel, mixed-regime and solve_flow tests
   187 passed, 16 failed. All 16 are runs through critical flow on 10-m nodes: an anchor that
   follows a depth inside a range of n < mu takes the floor away again there.
2. Second form (in the solver now): an anchor inside a range of n < mu stands at the top of that
   range (`anchor_last_top_fixed_channel_output.txt`): 203 passed, 0 failed, F_banks_fall among
   them. The other tests that use the floor (`anchor_last_floor_tests_output.txt`): 15 passed.
3. The two-range cases of A5 (`two_range_offset_last_output.txt`, rows "last"): the depths differ
   from those of the fit alone by 0 in every case but one, 7.7e-10 m there (dh_fl). H-step on
   10-m nodes: err 0.1032 with the offset from above, 0.0055 with "last", which is the error
   without the floor.
4. Mobile bed, a small gravel confluence (`anchor_last_mobile.py`): the two rules give the same
   thalweg and width (no node lies under a range there). This run does NOT exercise the offset.

Not yet measured: a mobile bed with nodes under a range or at bankfull below a spill range (the
agent's dyn-jump node 40, D 0.55 m; `cost.py`, `critical_runs.py`), the aggrading cobble case, the
cost of the second table lookup, and the step-to-step kick when a depth enters a range from below
(the anchor then moves from the depth to the top of the range).

5. Mobile bed, the two cobble cases of A4, both options, the two anchors side by side under one
   limit (`critical_runs.py`, OPTS=both BUDGET=150 NT=5, with and without ANCHOR=last; outputs
   `critical_runs_short_from_above_output.txt`, `critical_runs_short_last_output.txt`; the machine
   at a load of about 32, so the limit cuts earlier than in A4 and the rows compare with each
   other alone). dyn-up-inc: the same to every printed digit on 1,000- and 100-m nodes (5/5 steps,
   head -11.6176 and -14.5135 m); on 10-m nodes neither finishes a step in 150 s. dyn-up-agg:
   2/5 steps on 1,000-m nodes under both (head 65.1187 m from above, 64.7602 m with "last"; failed
   solves 47 and 42); 0/5 on 100- and 10-m nodes under both. Measurement: the anchor does not
   change whether the aggrading cobble case runs. The break and the jump were not run (they ran to
   the limit with and without the floor in A4).

## The aggrading cobble case against the exchange fraction Xi (2026-12-06, main session; dynamic width)

`XI=<value> python agg_diag.py 1000 6 [supply]` (outputs `agg_diag_xi*_output.txt`,
`agg_diag_supply1.5_xi*_output.txt`): the case as before (cobble, width on its law, 1,000-m nodes,
six steps of 1 yr), the exchange fraction set after the solver is built (k_n stays 0.8).

| supply over the channel's load | Xi | outcome | head after 6 yr |
|---|---|---|---|
| 1.25 | 0.1 (the case's) | first year 106 parts, 6 channels erased; load zero at 8 of 10 nodes | channel lost |
| 1.25 | 0.2 | first year 99 parts, 6 erased; later 2 and 4 more | channel lost; +116.88 m |
| 1.25 | 0.3 | one part per step, none erased | +18.06 m, width 443.7 m (from 368.0), depth 0.614 m (from 0.739), banks 0.578 m |
| 1.25 | 0.5 | one part per step, none erased | +16.93 m, 443.1 m, 0.623 m, banks 0.599 m |
| 1.25 | 0.7 | one part per step, none erased | +16.61 m, 443.1 m, 0.626 m, banks 0.609 m |
| 1.25 | 1 | one part per step, none erased | +16.43 m, 443.2 m, 0.627 m, banks 0.616 m; load 0.972 of the supply |
| 1.5 | 0.4 | 8 parts and 1 erased in the second year | channel lost; +64.55 m |
| 1.5 | 0.6 | one part per step, none erased | +33.74 m, width 518.1 m, depth 0.540 m, banks 0.509 m |

Measurement: the case runs, aggrades, steepens and widens, with its banks at its depth, where Xi
is above a value between 0.2 and 0.3 at a supply of 1.25, and between 0.4 and 0.6 at 1.5.
Hypothesis, stated before the runs at 1.5 and met by them: the exchange can pass at most Xi times
the channel's load to the floodplain, and the channel survives where that is more than the excess
of the supply over the load, Xi > supply / load - 1.

## The avulsion reset as a rate against the depth term alone (2026-12-07, main session; AW: "run your test")

Trial `_reset_rate` (off by default): the exchange's relaxation of bank height toward depth gets an
added rate of (the thalweg's rise over the last accepted part, positive part) / depth. Aggrading
cobble case, 1,000-m nodes, supply 1.25, Xi 0.1 (`RESET=0|1 XI=0.1 agg_diag.py 1000 6`; outputs
`agg_diag_xi0.1_reset0_output.txt`, `agg_diag_xi0.1_reset1_output.txt`):
- depth term alone: the first step stalls at 100 parts (StepStalledError), 0.76 yr in, 6 channels
  erased, 64 failed solves;
- with the reset: stalls at 100 parts 0.072 yr in, 4 erased, 80 failed solves.
Measurement: the reset, as built (lagged by one part; zero in the first part), does not carry this
case; it stalls sooner. Against: Xi 0.3 alone (no reset) carries it in one part per step (above).
Not diagnosed: whether the lag (the first part has no rate) or the strength is the cause.
