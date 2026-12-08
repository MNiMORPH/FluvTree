# "section" as the default fitted length

STATUS: COMPLETE (open items at the end)

Branch feature/section-default (worktree ~/models/FluvTree-section-default), from feature/dynamic-width at
94186aa. AW (2026-12-08): "It sounds like 'section' is the more physical answer. Switch to using it."

## Log (newest at the end)

- 2026-12-08: started. Read docs/analysis-bed-odd-even/NOTES.md (rounds 1-4, trial), docs/analysis-floor-exact/NOTES.md.
- 32c8b0f: "section" written for the scaled form (the refusal removed; X/h agrees with plain to 3.3e-11
  on the creek from 0.3 m under to 1 m over the bank top; test bites: raised before).
- a21f83d: with two flows "section" is "exact" in every place the divided length enters (`_fit_section`):
  the channel row's psi (`_energy_rows_two`), the outlet's and the level junction's, the floor per part
  (`_floor_c_channel`). Reason: two flows' rows are taken at sigma held; the divided section's e is not
  their decay (round 4: the rows' own weight, `_modal_rows`, was not proposed). Test: bit-identical to
  "exact" at 4 states; bites (raised before).
- a49bb76: E, S, e, s of the section factored into `_section_energy_slope`, `_section_e_s` (bit-identical
  on 1401 depths of the creek).

## What the system needs to be stable, and what n marks (AW, 2026-12-08: "Stability quantity is not a
## goal in itself. It's a convenient marker")

The discretized system: per reach the energy row (standard step, weight psi on the upper node)
G_j = z_j + E(h_j) - z_{j+1} - E(h_{j+1}) - L [psi S(h_j) + (1 - psi) S(h_{j+1})] = 0, with E and S of the
divided section and psi the fitted weight of the length X / (kappa S); in evolve, coupled to Exner on
each node, taken by backward Euler. Linearized about a uniform state (e = dE/dh, s = -dS/dh, r = L s),
three modes matter (from docs/note-stability-limit, docs/analysis-floor-exact, DERIVATION.md):

1. A departure of the depth passed node to node by the flow rows (fixed bed): ratio per cell
   A = (e - (1 - psi) r) / (e + psi r) = (n - r/2) / (n + r/2), n = e + (psi - 1/2) r. |A| < 1 iff n > 0
   (damped); A > 0 (not turned over) iff n > r/2. A Newton solve with |A| > 1 has no single answer
   (two starts differ; the 36 cases' failures before the floor).
2. The odd-even bed mode in time (DERIVATION.md): sigma = -4 q m (1 - kappa theta) / ((1 - lambda) L 2n);
   with m < 0 (the load falls as the depth rises at fixed discharge, true in bank and over the banks)
   it decays, and backward Euler's G = 1 / (1 + sigma dt) lies in (0, 1) at every dt, iff n > 0. The
   depth's response to an odd-even bed is -1/n per unit of bed: n small means a large response and a
   linear range that shrinks with it.
3. Two flows: the channel row's n_c at sigma held and the floodplain row's (docs/analysis-floor-per-part);
   with two flows "section" is "exact" (above), so this mode is not changed by this branch.

So the one quantity n marks both the flow's and the bed's odd-even stability, and n > 0 is the line.
mu = 0.1 (AW, 2026-12-04; 0.05 and 0.3 lose none of the 36 cases) is a margin: it bounds the depth's
response to an odd-even bed at 1/mu = 10 and keeps the linear range from vanishing. The floor makes n
>= mu by lowering E where n < mu; it changes the section's energy there, so it is a means, judged by
runs that stay stable and accurate.

Under "section": wherever e > 0, lam = e / s, A = exp(-r/e) in (0, 1) and n = (r/2) coth(r / (2e)) >
max(e, r/2): every step damps without turning over, at any cell length, in bank and over the banks.
Where e <= 0 (supercritical in bank; the false control just over the banks of a wide floodplain),
psi = 1, n = e + r/2 and A = e / (e + r): damped but turned over while -r/2 < e < 0, grown where
e < -r/2. "exact" over the banks keeps psi < 1 where e < 0 (its X follows the channel's Froude number):
n = e + (psi - 1/2) r is smaller there, so the false control is where the two differ, and "section"
gives the larger n. The floor under "section" is then needed only where e < mu - r/2 (short cells over
the false control; supercritical in bank), as for "exact" in bank.

Where n is not the whole story (measured in docs/analysis-bed-odd-even): the one long step that carries
water across the bank top. The load falls 30-fold in 5 cm there (m changes by that much within the
step), the linear range is fractions of a millimeter, and the head node's trap is in the step, not in
the linearized operator: n > 0 at every state does not keep one 0.1-yr step from the converged answer
(round 3: max |one step - 200 steps| 0.134 m under "section"). The marker is right for the operator; the
step length across the bank top is a separate accuracy question.

## The floor under "section"

Derivation. With kappa = 10/3, lam = X / (kappa S) = e / s exactly wherever e > 0 (in bank and over the
banks): r' = L / lam = r / e and, as for "exact" in bank (docs/analysis-floor-exact),
n = (r/2) coth(r / (2e)) > max(e, r/2) > 0. Where e <= 0, X = 0, psi = 1 and n = e + r/2. So the
form of n is "exact"'s, its corner at e = 0 of the divided section: in bank at critical depth (as
"exact"), and over the banks of a wide floodplain at both ends of the false control (e < 0 just over
the bank top), where "exact" has no corner (its X follows the channel's Froude number there).

Measured before the fix (n_floor.py, .out; TWO_STEEP, 5-m nodes, head node of a uniform 100-m reach):
least floored n 0.07825 at 0.7097 m, n < mu - 1e-4 over 0.7087-0.7473 m (178 of 9001 depths), the
upper range 0.7086-0.7533 m; n stays positive. e = 0 at 0.4672 m (critical depth, where `_floor_kink`
split), 0.71088 and 0.74739 m (not split). kink_quadrature.py, .out: the range's integral of the
friction term against scipy's quad over 40 lower ends: one interval or split at critical depth alone
6.25e-06 m; split at every e = 0 1.25e-12 m.

After the fix (8072ccb: split at every e = 0; 3b640fa: the least n and least e over the banks, by golden
section, join the scan): TWO_STEEP least floored n 0.09997 (n_floor.out; the in-bank 0.09997 is "exact"'s
own). kink_quadrature.out: 6.25e-06 -> 1.25e-12 m.

Sweep of the floored n (floor_sweep.py; 72 distinct sections: banks 0.8, 1.2, 1.5, 2.5 critical
depths, valley 500, 2000, 10000 m, nodes 5, 20, 100 m, plain and Debord; n on 1500 depths 0.1-4
critical depths; n does not depend on the bed slope, so the Froude rows of the first run repeat):
  section before the fix (floor_sweep_section_before.out): least 0.09650; 11 sections with depths
    under mu - 1e-4 (1 to 26 of 1500 depths), all just over the bank top (y/H 0.0004 to 0.11)
  section, corners split, 61 bank-top depths (floor_sweep_section_after.out): least 0.09898
  section, plus the least point (floor_sweep_section_after_golden.out): least 0.09976, one depth of 1500
    at 0.1 mm over the bank top in two sections (banks 1.2 hc, valley 10 km, 5-m nodes)
  exact (floor_sweep_exact.out, the floor path unchanged by this branch): least 0.09970
n <= 0 at no depth in any sweep. So the shortfall AW asked about: at worst 0.078 (TWO_STEEP, 5-m nodes)
before the fix, 0.0998 after, n always clearly positive; the cause was the quadrature corner and a
narrow range missed by the scan, both fixed locally. The remaining 0.0998 lies within 0.4 mm of a bank
top where s has its y^(2/3) onset inside the range (residual_case.out: Gauss against quad 1.1e-7 m);
not fixed (a graded split there would cost every quadrature more parts), and of the size "exact" has.

Tests (test_floor_section_length.py, 4): the corners are e = 0 (3 on TWO_STEEP); the floored n over
the false control (fails with the split at critical depth alone: 0.0891 on its 61 depths); a 2.7-mm
range found (fails without the least point: 0.0989); the divided rows' Jacobian with the floor acting
over the false control (7.1e-6 of the largest entry against central differences, the same over 1e-5,
1e-6, 1e-7 h; 4.5e-6 without the floor: the length's own derivative; "exact" 2.3e-7;
jacobian_false_control.out). bite.py, bite.out.

## Does n mark the odd-even bed mode over the banks? (odd_even_overbank.py)

A uniform reach at Beaver Creek's discharge, 10 nodes 100 m apart, banks lowered so that the flow
stands over them (the flow solved first: lowered 2, 5, 10, 20, 40 cm gives 0.8, 1.6, 2.5, 3.7, 5.1 cm
over), odd-even bed 1e-4 m (linear: 1e-5 gives the same G), one step. G, the bed's odd-even amplitude
after over before (odd_even_overbank_dt1e-3.out, .out; odd_even_overbank_dt.out):
  in bank (banks 0.3 m over the water): G 0.771 (dt 1e-3 yr), 0.277 (0.01 yr), both lengths, n 1.13
  dt 1e-3 yr, over the banks 0.8 / 1.6 / 2.5 / 3.7 / 5.1 cm:
    exact   G -0.385 / -0.448 / +0.132 / +0.768 / +0.997   n 0.87 / 1.08 / 1.79 / 3.56 / 7.15
    section G +0.470 / +0.494 / +0.652 / +0.870 / +0.997   n 2.82 / 3.67 / 4.88 / 6.55 / 7.58
  dt 0.01 yr: exact -8.2 / 133 / 506 / 13.0 / 0.97; section -1.9 / 3.75 / 553 / 6.2 / 0.97
Reading (measured, then hypothesis marked):
- At 1e-3 yr, where the base state barely moves in the step (3e-5 m of thalweg), "section" damps the
  mode without turning it over at every over-bank state; "exact" turns it over at 0.8 and 1.6 cm
  (e < 0 there, -0.26 and -0.51). n > 0 in every row under both, so n > 0 is not sufficient over the
  banks: the bed mode there involves the load's dependence on the depth and the exchange with the
  floodplain, which DERIVATION.md leaves out (the measured odd-even depth response has the opposite
  sign to -1/n). Hypothesis: the larger n of "section" (psi = 1 where e <= 0) is what keeps G positive;
  not derived.
- At 0.01 yr both grow it over 1.6-3.7 cm (|G| up to 553). The base state itself moves in that step:
  from a 5-cm start the thalweg cuts 1.8 cm ("exact") or 4.0 cm ("section") in one step
  (overbank_base_state.out), so G is not a linear mode about a fixed state there; it is the step
  across a changing state that rounds 2-3 named (the light Y's one-step pattern). Not chased further.
So n is the right marker for the flow rows and for the bed mode in bank; over the banks it is
necessary, not sufficient, and the step length across the bank top remains the open accuracy question.

## Moved tests (step 3) and how each is resolved

Default tier with "section" as the default before resolving: 1116 passed, 10 failed
(default_tier_first.out). Each:
1. test_bed_odd_even::test_default_length_is_exact: (b) now test_default_length_is_section.
2. test_depth_weight::test_the_light_y_at_half_a_meter...: (c) the divided start takes "exact". Under
   "section" the divided solution has node 8 at +7.7 mm (exact -22.0 mm) and the two-flow solve from it
   reaches the solver-start root +1.0455 cm (found -5.0615e-3 moved to +1.0455e-2): the test's second
   solution would not be seen. The two-flow rows are not changed (two flows are "exact").
3. test_floor_exact_length (the corner test; ValueError on the list of corners): (c) the file pinned
   to "exact" (autouse fixture): it tests the floor derived for "exact".
4-9. test_floor_on_a_mobile_bed, the table by rows and the drop point by point (3 cases each): (c)
   pinned to "exact": the reference by rows is the "exact" scan and corner; the "two" case's table
   differs under "section" by its bank-top depths and its split (D by 2.4e-6 m).
10. test_mixed_regime_flow::test_jacobian_with_the_fitted_weight_on_26_nodes, the bite: (c) read under
   "exact". Under "section" the miss without the weight's derivative is 3.7e-7 at that state (exact
   1.4e-2); in bank (depths 0.8 of these) 2.2e-7 under both; with 16 nodes over 15 km it bites under
   "section" (1.2e-2) and with 11, 26 nodes over 10, 25, 50 km it does not (jacobian_26.out): the
   derivative matters only where some node sits where X changes fast. The derivative under "section"
   bites in test_bed_odd_even's coupled Jacobian (miss 1.41 against its bound 5.0e-4).
The floor test on a short reach (round 4's failure 4) holds after the floor's fix.
After: default tier 1126 passed, 0 failed (default_tier.out; 1121 + 5 new).

## Measurements (step 4)

- 36 fixed-channel cases x 3 cell lengths (cases36.tsv, cases36_summary.out; floor 0.1, fit 10/3):
  one answer 36/36 at every length under both; far max 0.04409 / 0.02615 / 0.0157 (1000 / 100 / 10 m)
  under both; floored nodes at 10 m 13,599 under both; largest at any node 0.492 under both. 94 of 108
  identical, 14 differ: F_backwater 0.0343 -> 0.0422 (1000 m), 6.74e-4 -> 7.85e-4, 6.6e-6 -> 7.7e-6;
  F_banks_fall 0.0160 -> 0.0188, 2.64e-4 -> 2.99e-4, 2.8e-6 -> 3.2e-6; F_break 1.37e-6 -> 3.92e-6
  (100 m), 4.5e-6 -> 5.1e-6 (10 m); F_jump (10 m) far 1.26e-4 -> 1.71e-4, all 0.0201 -> 0.0278;
  F_valley_narrows 0.00452 -> 0.00256, 7.15e-5 -> 4.64e-5, 7.1e-7 -> 4.2e-7; two at round-off.
- Light Y (light_y.out; divided, fit 10/3): one 0.1-yr step, dz_t 5-9: exact +0.2362 -0.0556 +0.2413
  -0.0577 +0.3836 (3 alternations), section -0.0107 -0.0044 +0.1517 +0.3525 +0.3365 (1); 200 steps: 0
  and 0; max |one - 200|: exact 0.2918 m, section 0.1341 m.
- Default runs without a fitted weight (default_hash.py nofit): 0d582ceb...da82 at 94186aa and here,
  each item the same (default_hash_94186aa.out, default_hash_section.out).
- No configuration that ran at 94186aa raises now (no_raise.out, no_raise_94186aa.out: the same four
  two-flow-with-relief and two-flow-evolve refusals at both, nothing else).

## Cost, and the end

Profiled (the scaled form's Jacobian test with the floor, "energy"): the floor's table is rebuilt at
every change of the bank heights, and under "section" its n took the length's derivative it does not
use, its corners were bisected one at a time, and its golden section took 60 steps. 5a5b531 (bit-
identical) and 43c297c (30 steps): 32.5 s -> 18.3 s -> 14.2 s ("exact" at 94186aa 14.1 s). The 36 cases
under "section" at 43c297c against the run before these: 0 of 108 rows differ (cases36_final_compare.out);
light Y and the hash the same.

At 43c297c, 8 workers: default tier 1126 passed, 0 failed, 150 s (the 36 cases running beside it for
part of it; the round-4 trial with "section" and the old floor 137 s; "exact" at the base about 80 s):
the section length's secants cost about that much in the suite; not reduced further. Long tier 41
passed, 0 failed, 181 s.

## Where the default applies

`_fit_length = "section"` on the class. It takes effect wherever a fitted weight is used
(`solve_flow`'s default `friction_fit=10/3`; evolve and the constructor only when a fit is given) with
`flow_parts="divided"`, plain or scaled: the energy rows' psi, the outlet's and the level junction's,
the faces' (`_section`), and the floor. With `flow_parts="two"` every place takes "exact"
(`_fit_section`). Runs without a fitted weight are unchanged to the bit.

## Open, for AW

1. Over the banks n > 0 is necessary, not sufficient, for the odd-even bed mode (above): at 1e-3-yr
   steps "section" keeps it damped and not turned over at every state measured, "exact" turns it over
   at 0.8-1.6 cm; a marker that includes the load's dependence on the depth and the exchange is not
   derived.
2. One long step across the bank top still departs from the converged answer (light Y 0.134 m under
   "section", 0.292 under "exact"); the step length there is the lever (rounds 2-3).
3. The floored n reaches 0.0998 within 0.4 mm of a bank top where s's onset lies inside a range (not
   fixed: a graded split would add parts to every quadrature); "exact" has 0.0997 in the same sweep.
4. Two flows keep "exact"; the rows' own weight (round 4, `_modal_rows`) was not proposed.
5. The default tier takes about 150 s against about 80 s with "exact" (the length's secants).
