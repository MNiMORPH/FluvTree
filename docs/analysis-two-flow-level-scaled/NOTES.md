# Two flows with the level junction and the scaled form

STATUS: IN PROGRESS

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
