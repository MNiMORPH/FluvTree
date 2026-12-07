# Two flows with the level junction and the scaled form

STATUS: COMPLETE

Branch feature/two-flow-level-scaled (worktree ~/models/FluvTree-two-flow-level),
from feature/dynamic-width at 15c7e02. Job: make flow_parts="two" work with
junction="level" (a) and hydraulics_form="scaled" (b).

## Log
- Baseline at 15c7e02 (default_hash.py -> hash_before.out): A (split-weight's default hash)
  95bc634e74c07fff326eec1e2d5bf388932e69485ba092fe84bb34e323bb7375; B (divided level junction on the
  Beaver Y, divided scaled F_backwater, two-flow energy junction on the raised Beaver Y)
  6716a6c115934f811a9a9541a2ad98340b5c37a8761cbaa7187795221676e833.

## (b) The scaled form under two flows (BUILT)

### As built (`_shape_two_scaled`, `_geometry_two_scaled`, `_parts_two_scaled`)
- The section's shape is the scaled form's (`_conveyance_scaled`): k_c = K_c / (K b h^(5/3)),
  k_f = K_f / (K b h^(5/3)), a_f = A_f / (b h), and k_f / a_f (relief and Debord's factors written in
  these ratios: r = rf / rc, A_c / A_f = 1 / a_f), each with its exact derivative in h.
- Each part, with eta = h / h_ref, h_ref = (Q / (K b))^(3/5), Fr_ref^2 = K^2 h_ref^(1/3) / g and the
  floodplain's share phi = eta^(5/3) k_f sigma (= K_f sigma / Q):
  l_c = h + h_ref Fr_ref^2 (1 - phi)^2 / (2 eta^2); S_c = v|v|, v = (1 - phi) eta^(-5/3) / k_c;
  l_f = h + K^2 h^(4/3) (k_f / a_f)^2 sigma^2 / 2g; S_f = sigma|sigma|; the divided slope
  S = eta^(-10/3) / (k_c + k_f)^2; Q_c = Q (1 - phi), Q_f = Q phi. The discharge enters through h_ref
  alone and never divides. The floodplain's velocity head is also h_ref Fr_ref^2 (phi / a_f)^2 /
  (2 eta^2); at the equal-slope split (phi = k_f / kappa) the divided form's c_E is the
  discharge-weighted sum of the two, (1 - phi) (1 - phi)^2 + phi (phi / a_f)^2.
- `_geometry_two` dispatches to the scaled conveyances (K_c = K b h^(5/3) k_c, ...), so the split
  length, the mean slope, the divided split at base level and the coupled system's sections take
  the scaled section too; `_parts_two` dispatches to `_parts_two_scaled`.
- PROPOSAL (s_ref): Newton's unknowns are unchanged, eta of `_depth_scale` and s = sigma / sigma_ref
  (powers of two, exact). The scaled form is the section's arithmetic; the iteration is the plain
  form's. (sigma has no natural scale of its own in the scaled form: phi = eta^(5/3) k_f sigma is
  O(1) for sigma at the root of the slope that sigma_ref already is.)
- Limits at no discharge (h_ref = 0) or no depth: phi = 0, Q_c = Q_f = 0, S_c = 0, l_c = h, S = 0.
  (The plain form at Q = 0 and h > 0, not a reachable state, carries Q_f = K_f sigma and
  Q_c = -Q_f; both forms hold h = 0, sigma = 0 at a node with no discharge.)

### Checks (pasted)
- Parts and conveyances, scaled against plain at perturbed states (t1, then
  `test_scaled_parts_are_the_plain_parts`): F_banks_fall, F_backwater rough+Debord, F_uniform_steeper
  Debord, relief 0 and 0.2 m: every key within 1.0e-15 of its largest value; Jacobian of the scaled
  rows against central differences 3.8e-10 to 1.3e-09 of its largest entry.
- Solves (scaled_vs_plain.py -> scaled_vs_plain.out): every F_* case, plain and rough+Debord, dx 200 m,
  fit None and 10/3, and the light Y at normal flow and +0.1, +0.5, +1.0 m: |h_scaled - h_plain| at most
  2.38e-13 m (F_break, fit None; all others <= 8.55e-15 m), |phi| at most 2.08e-12. F_jump with fit
  10/3 fails under both forms (no floor).
- Evolve, the Beaver Y, one 1-yr step, two flows (scratch): 6 parts in both; scaled minus plain:
  z_t 6.11e-14 m, h 3.00e-14 m, b 8.07e-12 m, sigma 5.50e-15. Wall 37.4 s plain, 50.2 s scaled.
- Tests (tests/test_two_flow_level_scaled.py, test_scaled_*; 22 cases, 3 s); bites
  (bite_scaled.py -> bite_scaled.out): (1) Debord left out of the scaled shape: 8 fail; (2) dk_f/dh
  zeroed: 18 fail (Jacobians and the parts); (3) the floodplain's velocity head left out: 14 fail;
  (4) the plain parts at no discharge: 1 fails. The coupled-system Jacobian test does not bite on
  these (its section derivatives are differences, consistent with any section); it checks that the
  coupled system takes the scaled section.
- Suite with the scaled form in: all 758 passed (736 + 22 new), 214 s.

## (a) The level under two flows: the channel feels it on its own

### Base level (BUILT, `_felt_rectangle`, `_felt_two`; the outlet's row and `_outlet_two`)
- The outlet's reach ends on the section at base level: the outlet node's channel, banks and valley
  at the level's depth h_L, its discharge split as the divided channel splits it there (base level has
  no state). Only the channel's row ends there (as built in docs/analysis-two-flow), so only the
  channel's fade enters.
- The channel feels the level with its discharge Q_c held: E_c(h) = h + (Q_c / (b h))^2 / 2g,
  x_c = 1 - Fr_c^2 = 1 - (h_c / h)^3, h_c = (Q_c^2 / (g b^2))^(1/3). A rectangle: in u = h_L / h_c,
  felt in full for u >= u_2 = (1 - delta)^(-1/3) (the terms of `_parts_two` at h_L exactly); below
  u_1 = (1 + delta)^(-1/3) a control, E = h_c (e(u_2) - int_u1^u2 w dv), e(u) = u + 1/(2u^2) (1.5 h_c at
  delta = 0); in the band the integrals of w and dw/dx in closed form. The friction slope at the
  channel's depth on its subcritical branch, h_s = h_c G(u), Q_c |Q_c| / K_c(h_s)^2; the fitted
  weight's lam = h_s / S(h_s). Derivatives in h_L exact, through u and through h_c (Q_c follows the
  split, which follows h_L).
- Check of the closed form against the divided `_felt` (its table and bisection) on a deep
  rectangle, u 0.3 to 2.5, delta 0, 0.1, 0.3 (scratch t3): |E_felt - closed| <= 9.2e-13 m,
  |h_s - closed| 3.0e-12 m; derivatives against differences 8.4e-10.
- Effect (scratch t4; test `test_level_at_base_level_below_critical_is_not_felt`): U_Fr0.5, dx 100 m,
  level at 0.3, 0.6, 0.9 h_c above the thalweg at base level: two flows give the same depths at each
  (difference 0.0), equal to the divided channel's to 1.0e-12 m (fit 10/3) and 1.7e-14 (fit None); at
  1.3 h_c the outlet depth rises by 2.0e-02 m (fit None).
- Before this change the two flows took the level at its depth (no fade); where the channel at base
  level is subcritical the terms are the same floats (`_felt_two` returns `_parts_two`'s), so the
  defaults are unchanged (hash and suite below).
- Default unchanged with this in (default_hash.py): A 95bc634e74c07fff326eec1e2d5bf388932e69485ba092fe84bb34e323bb7375,
  B 6716a6c115934f811a9a9541a2ad98340b5c37a8761cbaa7187795221676e833, both equal to 15c7e02's. Suite:
  all 765 passed (265 s).

### The level junction (BUILT, `_energy_rows_two`)
Design, as built (each a PROPOSAL for AW):
1. Each tributary's last reach (node t to the section below it) ends as the outlet's does on a water
   level given at base level: the section below is node t's own channel, banks, valley and
   discharge on the trunk's thalweg under the trunk's water surface (depth h_m), its discharge split
   as the divided channel splits it there, the channel's row alone, the channel feeling that level
   on its own (`_felt_two`). With the fitted weight, the reach's weight is formed from node t and
   that section (lam_v = h_s / S(h_s)), as the divided level junction does.
2. The tributary's floodplain row of that reach is not a row, and the trunk's first node m is a head
   of the split (one friction slope in both parts), as a node with no water arriving is. Reason: the
   split relaxes downstream, and under the level rule nothing of the tributaries' energy reaches
   the trunk; the section below has no state for a floodplain row to set, and the trunk's sigma has
   no row left to set it but its own. The trunk's discharge is the sum of the tributaries' (the
   network's); only the split restarts.
3. Where the rules are one (identical tributaries, a trunk of their sum, normal flow) this gives the
   energy junction's depths and shares; under a backwater the trunk's split at m differs from the
   energy junction's (there it is mixed from the arriving floodplain rows).
4. Not written: split_weight="fitted" with the level junction (refused), and the coupled system of
   evolve with the level junction (refused, as before).

Dead end (measured, not kept): the first build ended BOTH rows of the tributary's last reach on the
section below, its floodplain taking the trunk's sigma (the floodplain's friction slope shared at
the junction as the water surface is), the floodplain rows summed into the trunk's row by discharge
share as the energy junction sums them. On the light Y it failed at every base level (normal, +0.1,
+0.5, +1.0 m, fit None and 10/3). At the divided level junction's solution its creek row (t = 9)
was -2.840 m: the creek's section below, its 0.43-m banks on the trunk's thalweg under the trunk's
depth, is deep over its banks, and the trunk's sigma times that section's floodplain conveyance far
exceeds the creek's 5.93 m3/s (Q_c < 0 there). Any split of the section below set by a slope rather
than by its own conveyance shares has this failure where that section is much deeper than the
tributary; the divided split keeps Q_f between 0 and Q.
(A floodplain-discharge sum, phi_m Q_m = sum of the arriving Q_f, was considered and not built: its
row does not depend on the trunk's sigma where the trunk's floodplain is dry, a singular Jacobian.)

### Checks of the level junction (pasted)
- In bank (harness Y of tests/test_junction_level.py, 1,000-m and 100-m nodes, fit None and 10/3,
  delta 0 and 0.3; scratch t7): two flows against the divided level junction, largest |dh| over
  sub+sub>sub, sup+sub>sub, sup+sup>sub, sub+sub>sup, sup+sub>sup, sup+sup>sup: 1.5e-09 m
  (sub+sub>sup, 100 m, fit None; the solve's tol is 1e-9), else <= 6.9e-11 m. Both methods fail
  alike on the supercritical tributaries at 100 m without the fit. In sub+sub>sup and sup+sub>sup
  tributary 0's channel at the trunk's depth is at u = h / h_c = 0.614: a control.
- Identical tributaries over their banks (banks 0.5 m, 0.17 m of water over them, phi 0.165; normal
  flow; start perturbed by 10 %; scratch t9): level against energy junction |dh| 1.7e-15 (1,000 m)
  and 1.4e-11 m (100 m), |phi| 2.3e-11; the level rows at the energy junction's solution 1.3e-14 and
  7.0e-11.
- Jacobian against central differences (jacobian_band.out and the tests): the light Y (normal, +0.3,
  +1.0 m), plain and scaled, fit None and 10/3, delta 0 and 0.3: <= 4.2e-10 of the largest entry.
  States with tributary 0's channel just below critical at the trunk's depth (u 0.95 to 0.99; not
  felt at delta 0, in the band at 0.3), in bank and with the section below over its banks (Q_c then
  follows the depth): junction rows <= 3.8e-10, all <= 5.0e-10; the section's depth on its
  subcritical branch 0.020 to 0.038 m above the level's there, so the fade's branch is exercised.

### The light Y (light_y_level.py -> light_y_level.out; flow alone; fit 10/3 unless named)
Two flows with the level junction converge at every base level (Newton iterations 4, 4, 7, 13 at
normal, +0.1, +0.5, +1.0 m; with fit None 4, 4, 6, 8). Rise of the creek's water surface at node 9
(its last node) against normal flow at base level [m]:

| base level | two, level | divided, level (no floor; floor 0.1 the same) | two, energy | divided, energy |
|---|---|---|---|---|
| +0.1 m | 9.8139e-03 | 8.9053e-03 | 5.2580e-03 | 5.2386e-03 |
| +0.5 m | 7.2275e-02 | 7.5367e-02 | 6.3828e-02 | 6.2923e-02 |
| +1.0 m | 0.4277 | 0.4918 | 0.3908 | 0.4574 |

Two-level minus divided-level water surface, creek nodes 5-9 at normal flow: largest 6.37e-06 m (node
9, in bank by 0.0316 m; its section below is over its banks, where the channel's head is not the
divided section's); at +0.5 m node 9 -3.09e-03 m, trunk up to 3.8e-03 m; at +1.0 m -0.064 m at nodes
8 and 9. At normal flow the creek's node 9 is in bank under the level junction (-0.0316 m) and over
its banks under the energy junction (+0.0097 divided, +0.0090 two).
Observation (not interpreted): at +1.0 m phi at node 9 is 2.60 (two, level) and 2.71 (two, energy):
the creek's floodplain carries more than the creek's discharge and its channel flows upstream there,
under either junction; node 9 is 0.40 m over its banks.

### Tests and bites (tests/test_two_flow_level_scaled.py, test_level_*; bite_level.py -> bite_level.out)
Tests: in bank equals the divided level junction (3 Y's x fit); identical tributaries over their
banks in normal flow equal the energy junction, and the level rows hold at its solution; the creek of
the light Y equals the creek alone with its base level at the trunk's water surface (+0.1, +0.5,
+1.0 m; water surface and phi to 1e-8); the light Y converges and the creek's node 9 rises with
base level; a supercritical tributary into a supercritical trunk: its row by hand with E = 1.5 h_c
holds to 1e-9 and its derivatives in the trunk's depth and sigma are exactly 0; the Beaver section
1 cm over its banks is felt in full by the channel where the divided `_felt` moves the depth by
>1 mm; base level below critical not felt; Jacobians (32 cases); refusals.
Bites (each makes tests fail): (1) the channel's fade off: 9 fail; (2) the energy junction's rows
under junction="level": 10 fail; (3) the section below's derivatives in h_m left out: 34 fail;
(4) the whole section's fade (divided `_felt`) in place of the channel's: 15 fail; (5) the section
below without its floodplain (all of Q in the channel): 7 fail.

### Default unchanged, final (default_hash.py -> hash_after.out)
A 95bc634e74c07fff326eec1e2d5bf388932e69485ba092fe84bb34e323bb7375 and
B 6716a6c115934f811a9a9541a2ad98340b5c37a8761cbaa7187795221676e833, equal to 15c7e02's. Suite: all 813
passed (736 before + 77 new), 328 s.

## Open (for AW)
1. The coupled system of evolve with the level junction under two flows: not built (refused, as
   before). It needs the channel row of each tributary's last reach in `_rows_two_system`, with the
   section below's derivatives in node t's width and banks (as the divided `_junction_rows` has them).
2. split_weight="fitted" with the level junction: refused (the section below has no split length).
3. Relief: the channel's fade is a rectangle's whatever the floodplain; the floodplain never meets a
   level (no floodplain row ends on one), so relief needs nothing more here.
4. phi > 1 at the creek's last node at +1.0 m under either junction (above): measured, not chased.
