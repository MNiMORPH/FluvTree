STATUS: COMPLETE

# Equal-water-level junction rule (`junction="level"`)

Worktree `/home/awickert/models/FluvTree-backwater`, branch `feature/dynamic-width`, started at HEAD 5a61a83
(another session committed 7d8cdf2, network.py base-level methods only, during this work). Run every
script from the worktree root: `PYTHONPATH=src:tests /home/awickert/anaconda3/bin/python docs/analysis-junction-level/<script>`.
Every output below was produced with `evolving_channel.py` sha1 582ec809b7a6; the committed file differs
from it by one comment (a method name in `_energy_atoms`).
Not committed, as in the confluence harness: `refs/` (31 MB; `refs_stage.py` remakes it in about
30 s) and `matrix_level_results.csv` (*.csv is ignored; `matrix_level.py` remakes it in about 4 min;
its summary is `summary_level_output.txt`).

## Design (as built)

Constructor argument `junction` of `EvolvingChannelSolver`: `"energy"` (default, the rule before) or
`"level"`; anything else raises ValueError; `fluvtree.EvolvingChannel` passes it through
(`**solver_options`). `"level"` with `_energy_form = "centered"` raises ValueError in `_energy_rows` and
`_system`. Topology: `_trib_end`, the nodes whose node below has more than one node above (each
tributary's last node `t`; its node below `m` is the trunk's first node). No state is kept on the solver.

The row of each `t` (`_energy_atoms` holds the first three terms, `_junction_rows` the rest):

    z_t[t] + E_t(h_t) - L psi S_t(h_t) - [z_t[m] + E_v(h_m)] - L (1 - psi) S_v(h_m) = 0

The section below (`_junction_below`): node t's own section, i.e. `_section` over all nodes at the
depths `hv` = h with `hv[t] = h[m]`. So: node t's channel width, bank height H_t, valley width,
discharge, and with `stability_floor` node t's own floor D at depth h_m (what `_boundary` does for a
level at base level: node o's table at the level's depth). Its bed is z_t[m] and its depth h_m, so its
water surface is the trunk's. With `friction_fit`, psi of reach t is
`_fitted_psi(kappa L (S_t/h_t + S_v/h_m) / 2)`, written into the arrays of `_fitted_weight` before the
atoms are formed, so the atom `-L psi S_t` uses it. Without the fit psi = `_friction_weight` (0.5).
Sediment faces: unchanged (`_face_slope` still reads the trunk's own energy level at m).

The bed of the section below: z_t[m], as the brief states, kept. It is the better-posed of the two
choices: the depth below the trunk's water surface measured from the tributary's own thalweg would be
negative where a tributary hangs above the trunk's water surface. Its banks stand H_t above z_t[m],
not at z_f[t]; this matters only for flow over the banks at the junction (not exercised here).

Derivatives of the row (forward differences of 1e-7 of the depth, as `_section_with_partials`):
- h_m: `-(dE_v/dh + L (1 - psi) dS_v/dh) + q (dS_v/dh - S_v/h_m)/h_m`, with q = d row / d r =
  `-L (S_t - S_v) dpsi kappa L / 2` (0 without the fit);
- z_t[m] (coupled system only): -1;
- node t through the weight: `q (dS_t/dk - [k = h] S_t/h_t)/h_t`;
- node t's H and, in `_system`, its width following h_t and H_t (`d[k]["b"]` of
  `_section_with_partials`): the section below evaluated at (h_m, H_t + dH, b_t + db/dH dH) and
  (h_m, H_t, b_t + db/dh dh): `-(dE_v + L (1 - psi) dS_v) + q dS_v/h_m`; through `add_section`
  these go to z_t[t] (minus), z_f[t] (plus), h_t.
The terms of node t's own section (E_t, S_t at fixed psi) stay with the atoms and the existing code.

## Checks

### 1. Default unchanged
- Suite before any change: `tests/run_tests.py all` -> `all: 564 passed, 0 failed, 0 skipped or
  expected to fail, in 117 s` (`baseline_suite_output.txt`).
- Suite with the code in, before the new tests: `all: 564 passed, 0 failed ... in 138 s`
  (`suite_after_code_output.txt`).
- Matrix, default rule, every run (not a sample): `matrix_level.py` reran all 768 runs with
  `junction="energy"` (floor+fit and defaults) and `summarize_level.py` compared each row with
  `docs/analysis-confluence-flow/matrix_results.csv` (written at HEAD ea4712b):
  `(1) energy rule now against matrix_results.csv: 2304 of 2304 rows identical in every field; largest
  |difference| dAB 0.0e+00, err_all 0.0e+00, err_far 0.0e+00; convergence flags that differ 0, 0`.
- Suite with the new tests: `all: 576 passed, 0 failed` (`suite_final_output.txt`; 564 + 10 here + 2
  of the other session's `test_base_level_fields.py`).

### 2. Jacobians (`jacobians.py` -> `jacobians_output.txt`)
Largest |J - central difference| / largest |J| over the energy rows and over the two junction rows.
Harness Y, 4:1, 1,000-m nodes (all columns) and 10-m nodes (columns of the last three tributary
nodes and first three trunk nodes); (a) `_energy_rows`, (b) `_system` (width held); (c) the sand Y of
`test_dynamic_confluence.py` (width following, widths moved by >= 8.8e-02 of themselves). "without":
the junction rows' miss with `_junction_rows`' derivatives zeroed. Excerpt:
```
sub+sub>sub_4:1 dx 1000 floor+fit (a) 2.1e-07, junction 2.0e-07 (without 9.6e-02)  (b) 2.1e-07, 2.0e-07 (without 9.6e-02)
sup+sub>sub_4:1 dx 1000 floor+fit (a) 2.2e-07, junction 2.2e-07 (without 1.2e-02)  (b) 2.2e-07, 2.2e-07 (without 1.2e-02)
sub+sub>sup_4:1 dx 1000 floor     (a) 2.2e-07, junction 2.2e-07 (without 2.1e+01)  (b) 2.2e-07, 2.2e-07 (without 2.1e+01); floored 1
sub+sub>sup_4:1 dx 10   floor+fit (a) 2.1e-06, junction 2.4e-06 (without 1.9e+00)  (b) refused (see below); floored 1
sand Y 8000+4000 floor+fit (c) energy rows 1.5e-08, junction rows 1.6e-08 (without 9.0e-01)
```
All 24 harness lines (none / fit / floor / floor+fit) and 4 sand lines are in the output: (a) <= 2.4e-06
everywhere, (b) <= 2.3e-07 on 1,000-m nodes, (c) <= 1.7e-08. "floored": the floor acts at the section
below in the 10-m sub+sub>sup cases and the 1,000-m "floor" case only; the width-following check (c)
has no floored section below (sand, Froude well below one).

FINDING (coupled system on short cells): on 10-m nodes `_system` refuses every state near the
level-rule solution: the face slope below tributary 2's last node (node 1999, 0.4 m2/s) is negative
(-7.4e-03 to -3.5e-02). `_face_slope` reads the drop of the TRUNK's energy level, and with equal water
surfaces a slow tributary's energy level lies below the trunk's by the difference of velocity heads,
which on short cells exceeds the bed's fall over the gap. The energy rule cannot meet this (its row
puts node t's level above node m's by the friction). The sediment faces were left unchanged (brief).
Recommended: the face below t takes its slope from the drop to the section below,
`(level_t - z_t[m] - E_v)/L = psi S_t + (1 - psi) S_v > 0`. On the 2-km sand Y this does not arise.

### 3. Identical tributaries (`reduce.py` -> `reduce_output.txt`)
validate.py's six combinations, 1:1, both option sets, 1,000 / 100 / 10 m:
`Where both converged: largest |level - energy| 0.00e+00 m, |level - single| 2.65e-07 m, level rows at
the energy solution 4.90e-10 m`. (0.0 exactly: the trunk is the tributary scaled by 2, which is exact in
floating point. 2.65e-07 is the energy rule's own network-against-single difference, defaults,
sub+sub>sup, 100 m, as in validate_output.txt. The four runs that fail under the defaults on 10 m, and
one on 100 m, fail alike under both rules and in the single reach.)

### 4. Against the stage-rule reference
`refs_stage.py` made the stage-rule references (128, in `refs/`; `confluence_cases.network_reference`,
rule "stage", 2-m nodes). NOT an outside model: the harness's own HEC-RAS-type method; its stage rule
puts the tributary's section at x = 10 km on the trunk's thalweg at the trunk's depth, or at the
tributary's critical depth where the trunk's depth is below it, then one standard step. "Before" is
the energy rule against the energy-rule reference; "after" the level rule against the stage-rule
reference.

Matrix (`matrix_level.py`, `summarize_level.py` -> `summary_level_output.txt`), floor+fit:
```
energy vs energy 4:1  dx 1000: 64/64/64 far 0.0480 all 0.3481 (m, 10000) | dx 100: 64/64/64 far 0.0012 all 0.4381 (t2, 9900) | dx 10: 64/64/64 far 0.0004 all 0.6479 (t1, 9980)
level  vs stage  4:1  dx 1000: 64/64/64 far 0.0426 all 0.2955 (m, 10000) | dx 100: 64/64/64 far 0.0046 all 0.3263 (t1, 9900) | dx 10: 64/64/64 far 0.0012 all 0.5496 (t1, 9990)
level  vs stage  1:1  identical to energy vs energy 1:1 (64/64/64 at every spacing).
```
(one answer / far within the suite's tolerance / runs; all 384 level runs reach one answer from two
starts.)

F1 (`failures_level.py` -> `failures_level_output.txt`): GONE. sub+sub>sup 4:1, 100 m, tributary 2's
last node: error 0.4381 -> 0.0084 ((1 - psi) L S_below 0.2317 m -> 0.0997 m; S_below 0.02073 -> 0.00332).
1,000 m: t2 far 0.0480 -> 0.0003. sub+sub>sub 4:1, 1,000 m: t2 far 0.0382 -> 0.0105.

F2: UNCHANGED in cause (out of scope). sup+sup>sup 4:1: trunk's first node still at its own normal
depth 0.3922 (stage reference 0.3028; energy reference 0.2910). Tributary 1's largest error 0.6479 ->
0.5496 (10 m; the oscillation now one node: last five 0.5351, 0.5388, 0.5335, 0.5410, 0.8315 m),
0.0424 -> 0.0786 (100 m), 0.0041 -> 0.0061 (1,000 m).

F3: GONE. sub+sub>sub 4:1: defaults on 10 m now converge from both starts (|hA - hB| 2.0e-10 m; before:
neither, 0.36 m); floor+fit on 10 m, tributary 1's last node 0.8145 m, Froude 0.70, stage reference
0.8124 (before 0.5022 m, Froude 1.44, against 0.7801). Tributary 1 is not choked under the stage rule
(reference 0.7616 at x 9998, above its critical 0.6391).

NEW, at the junction, where the trunk's depth is below the tributary's critical depth (sub+sub>sup
4:1 and its kin, the larger far errors on 100 and 10 m above): the section below tributary 1
(1.6 m2/s) at the trunk's 0.3922 m is supercritical; its specific energy 1.2407 m (floored on 10 m:
1.0074 m) exceeds the tributary's least, 0.9587 m, and drowns tributary 1's end: last node 1.2712 m
against the stage reference 0.9584 (100 m, error 0.3263), 1.0527 against 0.7930 (10 m); t1 far
0.0046 / 0.0012. This is the brief's rule as stated; the outlet with a water level given below
critical has the same property (`_boundary`). Recommended alternative (not built): the section below
at max(h_m, its critical depth), as the stage reference has it, a control at critical depth.

Defaults with the level rule on long cells: sub+sub>sub 4:1, 1,000 m, tributary 1's last node 2.0026 m
(Froude 0.18) against 1.0146 (the mean of two friction slopes over 1,000 m, the section below at
the trunk's depth near critical for the tributary's discharge). Only floor+fit was asked for the matrix.

### 5. Mobile bed (`mobile_smoke.py` -> `mobile_smoke_output.txt`)
Sand Y 8,000 + 4,000 m3/s, 2-km nodes, 10 steps of 25 yr: one part per step with either rule; budget
`relative difference 8.3e-11` (level) and 8.0e-11 (energy), tolerance of the tests 1e-6. Level minus
energy after 250 yr, defaults: thalweg largest 1.8172e-01 m (segment 1, x 58,000 m), floodplain
2.1114e-01 m, width 7.1236e+01 m, depth 1.4214e-01 m, the last three at the tributaries' last nodes;
trunk's first node thalweg -9.8280e-02 m. With floor+fit: 1.7218e-01, 1.9869e-01, 6.0182e+01,
1.2995e-01. Not judged.

### 6. Regression tests (`tests/test_junction_level.py`, 10 tests; subsets flow, dynamic, network)
Each reads the rule's quantity: the junction row written out by hand from single sections; tributary
0's water surface against the same tributary alone with the network's water level given at the trunk's
first node (identity, 2.842e-14 m; under the energy rule 3.961e-01 m: `row_off_output.txt`); the
Jacobians (with an in-test bite: derivatives of `_junction_rows` zeroed -> miss > 1e-2); depths of
identical tributaries; the process argument; a two-step mobile run's junction row and budget.
`bite.py` -> `bite_output.txt` runs the file (0) as it is, (1) option off (constructor forced to
"energy"), (2) the new terms removed (part and derivatives zero, weight not re-formed): every test
passes in (0) and fails in (1) or (2) (identical tributaries passes in (1), as it must; the process
test passes in (2), as it must).

## Proposals (choices of mine)
- `_trib_end`: a tributary end is any node whose node below has more than one node above.
- Finite-difference steps of the junction derivatives: forward, 1e-7 of the depth (as
  `_section_with_partials`); the section below with `rouse=False` (E and S do not depend on it).
- Test tolerances: row 1e-9 m; identity 1e-7 m; Jacobian 1e-5 relative, bite > 1e-2; identical
  tributaries 1e-12 m and rows 1e-9 m; mobile row 1e-6 m (the solve's tol), budget rel 1e-6.
- Jacobian checks: the 10-m coupled check about the solved flow, moves 1/100 of the 1,000-m ones.

## Dead ends
- The coupled Jacobian check on 10-m nodes: refused by `_system` (negative face slope), see 2.
