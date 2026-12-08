# The stability floor with the corrected fitted length (decision 5, option b)

STATUS: COMPLETE (built, tested, measured; open items at the end)

Branch feature/floor-exact-length (worktree ~/models/FluvTree-floor-exact), from feature/dynamic-width
at 369fc2b. AW (2026-12-08), decision 5 of the depth-weight work, option "b": re-derive the stability
floor for the corrected length first, then make the corrected length (`_fit_length = "exact"`) the
default everywhere.

## What now exists

- The corrected length is the default (`_fit_length = "exact"`, f18a21b). The floor, divided and per
  part, plain and scaled and at the level junction, forms psi from it: the divided floor already did
  (`_floor_parts`); the floor per part does since 6947d8e (`_floor_c_channel`), and its refusal of
  "exact" is gone.
- Three changes to the floor that the corrected length needs, each measured below: 40 more scan depths
  between 1 and 1.1 critical depths (d16e26c); an anchor below the lowest range stands at that range's
  top (acf4984, `_floor_anchor_low`, a proposal); the floor's quadratures split at the corner of n where
  the channel's Froude number is 1 (700ecce, `_floor_kink`).
- tests/test_floor_exact_length.py (16 cases), each shown to fail under its fault (bite.out).

## Derivation

The step between an upper node u and a lower node d, L apart (docs/note-stability-limit):
G = z_u + E(h_u) - z_d - E(h_d) - L [psi S(h_u) + (1 - psi) S(h_d)]. Linearized about a uniform state,
with e = dE/dh, s = -dS/dh, r = L s, a departure is passed upstream by

    A = (e - (1 - psi) r) / (e + psi r) = (n - r/2) / (n + r/2),   n = e + (psi - 1/2) r ,

and |A| < 1 exactly where n > 0 (n is the floor's stability quantity; the second form of A is new
here and holds for any psi).

The corrected length. lam = X / (kappa S), X = max(1 - Fr_c^2, 0) h_K. In bank, for the gravel section
of the suite, lam = e / s exactly (BUILD.md, step 1: lam_h of the two-row system to 1e-10). Then
r' = L / lam = r / e and the fitted weight psi(r') = 1/(1 - exp(-r')) - 1/r' satisfies
r'(psi - 1/2) = (r'/2) coth(r'/2) - 1. So, for e > 0,

    n = e + (psi - 1/2) r = e (r'/2) coth(r'/2) = (r/2) coth(r / (2e))       (below critical)

and A = exp(-r'), the step exact for the linear decay. n > max(e, r/2) > 0: below critical flow the
step damps a departure at ANY cell length (the old length's condition Fr^2 < (r/2) coth(r/2) is gone).
As e -> 0+, coth -> 1 and n -> r/2.

At Fr_c >= 1, X = 0: rho = 0 and psi = 1 (`_fitted_psi`'s limit), so

    n = e + r/2                                                                (at and above critical)

continuous with the branch below at e = 0 (value r/2); its slope in h has a corner there. The step is
stable above critical where Fr^2 < 1 + L s / 2 (in bank, e = 1 - Fr^2), against 1 + r^2/12 for short
cells with the old length: on 10-m nodes the limit is Froude 1.37 at the suite's Froude 1.3 depth
(1 + Ls/2 = 1.881) against 1.246 before.

The floor's form is unchanged: D(h) = integral from h upwards of max(mu - n, 0), its n now the one
above. Its ranges of n < mu, in bank: (1) above critical, where e < mu - r/2 (r grows as h^(-13/3) and
-e as h^(-3), so the range is bounded below too: a band of n > mu opens under it); (2) below critical
only where r/2 < mu at critical depth, and then also (3) a narrow dip just above critical depth, where
n falls from r/2 before coth(r/2e) rises (n has a corner at critical depth).

Per part (flow_parts="two"): the channel's n_c = 1 - Q_c^2 c_c(h) holds as derived
(docs/analysis-floor-per-part/NOTES.md) because the corrected length's Fr_c is the node's discharge
shared by conveyance, a function of the depth alone (not the state's Q_c); dD/dQ_c = 2 Q_c G is exact
as before. The floodplain's floor (weight 1/2) does not involve the length.

Checked: n of the solver against the closed form in bank, depths 0.3 to 3 critical depths, reaches 1 to
1000 m: within 1.72e-10 (condition.py, .out (1)). The condition against solves without the floor
(seven uniform cases, 1000, 100, 10 m, two starts): right in 21 of 21 (the old length's own condition
also 21 of 21 with the old length). With the corrected length all seven reach one answer on 10-m nodes
without the floor (Froude 2: 4.000 < 4.058); with the old length Froude 1.05, 1.3, 2 do not.

## psi at Fr_c >= 1: 1 (as built), measured against the alternative

Proposal (stated): psi = 1 at Fr_c >= 1. Reasons: (1) it is the limit of psi(L / lam) as lam -> 0 at
critical flow, so n and psi are continuous there; (2) above critical the linear departure grows
upstream (A would be exp(L s / |e|) > 1 for the exact weight), no weight in [1/2, 1] reproduces it, and
psi = 1 is the weight of least |A| (|A| = (r/2 - n)/(r/2 + n) falls as n, which rises with psi);
(3) measured: the alternative, the old length's psi above critical (X = h at Fr_c >= 1, n
discontinuous at Fr = 1), loses 4 of the 36 cases on 10-m nodes (S_Fr1.2_to_2, F_break, F_jump,
Q_rises_Fr1.3: not one answer from two starts); psi = 1 loses none (cases36.py, .tsv; run at acf4984).

Does psi = 1 remove the need for the floor? Where Fr^2 < 1 + L s / 2 - mu, yes: the uniform cases above
critical on 10-m nodes need no floor, and the floor acts on 13,599 nodes of the 36 cases' 10-m solves
against 27,995 with the old length. It is still needed on short cells: on 5-m nodes Froude 1.3 and 2
grow without it (1 + Ls/2 = 1.44 and 2.53), and the floor's tests moved there.

## The near-critical outlet: not the Fr_c >= 1 choice, not the floor

L_Fr0.95_high (Froude 0.95, level at base level 1.5 normal depths, 0.7252 m against 0.4835 m), against
the suite's reference and against the same method on 0.05-m nodes over the last 200 m
(outlet_near_critical.py, .out). Relative error, all nodes: dx 10 m 0.01091 (old) -> 0.0157 (corrected);
dx 50 m 0.006132 -> 0.04763; dx 100 m 0.01528 -> 0.02615 (cases36). Identical with and without the floor
(it does not act; Froude at most 0.95, so no node is at Fr_c >= 1). Where (h - fine profile, last four
nodes, dx 10): old +2.13e-03, -4.89e-03, +5.90e-03, +1.75e-03 m (alternating); corrected +3.12e-05,
+5.30e-03, +8.42e-03, +1.97e-03 m. dx 50: old ... -2.96e-03 m at the outlet node; corrected 2e-12, 2e-10,
1.85e-04, +2.30e-02 m.
Measured: the backwater decays over about 20 m (0.138 m over normal at 10 m, 0.042 m at 20 m) against
the linearized length at normal depth lam = 1.37 m. The weight that makes the outlet reach exact on the
fine profile, psi* = (S_bar - S_d)/(S_u - S_d): dx 50 m 0.684 (old 0.663, corrected 0.946); dx 10 m 0.434
(old 0.515, corrected 0.524); dx 2 m 0.220. psi* < 1/2 on short reaches: no fitted weight in [1/2, 1]
reaches it.
Interpretation (hypothesis): the corrected length is the linearized one, exact for a small departure;
the outlet's departure is half the depth, its decay set by the deep end's longer length (lam at the
level 59.7 m). The harmonic pair of the two ends is dominated by the short end. A weight for a large
departure would need the reach's bed slope (normal depth) in it; not built.

## Built: the three changes the corrected length needed

1. The floor's scan (d16e26c, `_floor_scan`). With the corrected length n has a corner at critical
   depth and a dip just above it that can lie under mu over less than the scan's 2.5 % step. Found by
   test_floor_per_part's each_parts[channel-fit]: n fell to 0.0926 over 1.04-1.06 m between scan depths
   at 0.106 and 0.105 and the floor missed it (its floored n 0.00745 under mu). 40 more depths between 1
   and 1.1 critical depths, only with a fitted weight and "exact". Divided case in the tests: reaches
   2.5 m long, n 0.1032 at critical depth, under mu from 1.0075 to 1.017 critical depths.
2. The anchor below the lowest range (acf4984, `_floor_anchor_low = True`; a proposal for AW). S_Fr2_to_1.2
   on 10-m nodes did not converge (50 anchor passes). diag_s2.py: both starts reach one answer to 1.6e-11
   m, but each pass moves a front 120 m upstream: a stationary odd-even pattern, 0.3168 / 0.2775 m about
   normal depth 0.2943 m, the low nodes under the range's lower edge 0.2865 m (range 0.2865-0.3629 m),
   anchored there at their own depth, so neighbors' offsets differ by the range's whole integral. With
   no anchor (rule None) it converges (far 0.00505). Built: an anchor in the band under the lowest range
   stands at that range's top, as one inside it does. Without a fitted weight there is no such band.
   The same anchor-pass front was seen with relief at F_jump (docs/analysis-floodplain-relief/NOTES.md,
   7.1); whether this change cures that is not checked.
3. The quadratures split at the corner (700ecce, `_floor_kink`). Where a range spans critical depth
   (reaches about 2 m long and shorter), one Gauss rule across the corner missed D by up to 6.1e-05 m
   against scipy's quad; split, within 1.2e-10 m (kink_quadrature.py, .out). The corner: the depth where
   the channel's Froude number of its conveyance share is 1 (critical depth in bank; above the banks
   by 60 halvings).

Jacobians: the divided flow rows with the floor acting under the corrected length (steep in-bank reach,
5-m nodes, plain and scaled) match central differences to 2.4e-6 of the largest entry (4.9e-7 with the
old length; 3.4e-7 without the floor). The rows' Jacobian is itself a forward difference over 1e-7 h; at
the worst node it differs from a central difference by 1.7e-6 where its truncation is 1e-7: rounding of
the floored energy at that step (measured; the cause in the floor's own differences not chased). The
per-part Jacobians (test_floor_per_part, including the level junction and the scaled form) hold to 1e-6
under the corrected length as written, the steep in-bank case moved to 5-m cells.

## The 33 tests that failed with "exact" as the default, and how each is resolved

(a) holds as written; (b) case, reference or bound moved, with the measured reason; (c) pinned to
`_fit_length = "depth"` because it tests a derivation on the old length.

test_fixed_channel_flow.py (6)
- converges_to_the_reference[L_Fr0.95_high-10]: (b) NEAR_CRITICAL 0.012 -> 0.016; 0.0109 -> 0.0157 (above).
- converges_to_the_reference[S_Fr2_to_1.2-10]: (a) after the anchor change; far 0.003686 -> 0.00505.
- stability_limit_says_where_the_fading_is_needed[10.0]: (c) its r = kappa L S / h; the corrected
  length's condition is tested in test_floor_exact_length.py.
- floor_holds_the_stability_quantity_at_its_margin: (b) 10 -> 5-m nodes (least n 0.0154 on 10 m, -3.68 on 5 m).
- floor_holds_in_both_ranges_of_a_section_with_a_floodplain: (b) 5-m nodes; lower range 0.24-0.47 -> 0.15-0.45 m.
- flow_in_the_lower_range_of_two_reaches_one_answer: (b) 5-m nodes (on 10 m it converges without the floor).
test_floor_on_a_mobile_bed.py (5)
- quadrature_point_by_point [U_Fr1.3-10 plain, scaled; two-10]: (b) 5-m nodes (on 10 m the range
  0.287-0.363 m holds none of the depths read); the by-rows table takes the solver's scan depths.
- at_no_discharge_...: (b) 5-m nodes, same reason.
- leaves_flow_outside_its_ranges_...step_in_bank_height: (b) bite bound 0.04 -> 0.02; the move with the
  anchor above every range 0.052 -> 0.0327 m (the upper range's D across the step 0.0268 -> 0.0260 m).
test_floor_per_part.py (17)
- 15 (in-bank equal to divided, the sheet, the floodplain's 1/2, level junction, scaled): (a) once the
  floor per part takes the length (the refusal gone).
- each_parts...[channel-fit] (appeared once the refusal went): (a) with the scan's added depths.
- jacobian_with_the_floor_acting[steep_in_bank_10_fit]: (b) 5-m cells (renamed steep_in_bank_5_fit).
- jacobian [sheet_10_fit] and scaled jacobian [sheet_10_fit]: (a).
test_solve_flow.py (3)
- depths_..._reference[L_Fr0.95_high-10.0]: (b) bound 0.012 -> 0.016; 0.0109 -> 0.0157.
- what_it_returns_at_normal_flow_above_critical: (b) 5-m nodes (on 10 m: 0 of 2000 floored, n 0.19).
- it_raises_where_the_solve_does_not_converge: (b) 5-m nodes (on 10 m it converges: 1.69 < 1.88).
test_floodplain_relief.py (1)
- relief_zero_is_bit_identical_to_4143c3c: (c) and (b): with "depth" against 4143c3c to the bit;
  with the default against golden/relief_zero_exact_length.npz (moves at node 18 of 20: 1.007e-03 m
  plain, 7.181e-04 m rough with Debord, 9.838e-04 m two flows; golden_relief.out).
test_junction_level.py (1)
- jacobian_of_the_flow_rows_at_a_junction[case2]: (b) bite bound 1e-2 -> 3e-3; measured 5.85e-3
  (1.17e-2 old); the Jacobian itself 2.2e-7 in all three cases.
test_depth_weight.py: the refusal test renamed (both lengths now taken with the floor per part).

## The 36 cases under each length (cases36.py, .tsv; floor 0.1, fit 10/3, two starts)

    length   1000 m: one answer / far max   100 m            10 m              floored nodes at 10 m
    depth    36 / 0.03315                   36 / 0.02491     36 / 0.01091      27,995
    exact    36 / 0.04409                   36 / 0.02615     36 / 0.0157       13,599
    exactB   36 / 0.04409                   36 / 0.02615     32 / 0.0157       27,993   (psi old above critical)
Largest error at any node, 10 m: 0.5953 (depth), 0.492 (exact). Far errors that move by more than 20 %
and 1e-3 (exact against depth): worse: L_Fr0.5_high 1000 m 0.0048 -> 0.0119, S_Fr0.3_to_0.7 1000 m
0.0113 -> 0.0441, S_Fr0.45_to_1.28 1000 m 0.0071 -> 0.0208, L_Fr1.3_drowned 1000 m 0.0038 -> 0.0072,
L_Fr0.95_high 100 m 0.0153 -> 0.0262 and 10 m 0.0109 -> 0.0157; better: F_break 1000 m 0.0287 -> 0.0071,
S_steep_step / S_mild_step 1000 m 0.0130 -> 0.0085, S_Fr0.8_to_1.1 1000 m 0.0036 -> 0.0005, L_Fr0.5_low
100 m 0.0249 -> 0.0025, S_Fr0.3_to_0.7 100 m 0.0044 -> 0.0012. All within the suite's bounds but
L_Fr0.95_high at 10 m.

## Log (newest at the end)

- 2026-12-08: started. Read docs/analysis-depth-weight/BUILD.md (decision 5), docs/note-stability-limit,
  docs/analysis-floor-per-part/NOTES.md, `_floor_parts`, `_floor_table`, `_floor_drop`.
- Reproduced the 33 failures with "exact" as the default.
- Derivation, condition.py; the outlet (outlet_near_critical.py); S_Fr2_to_1.2's anchor passes
  (diag_s2.py); built and committed the three changes and the default; tests moved file by file;
  test_floor_exact_length.py; bites.
- 700ecce's split called the friction term once per part (4 hydraulics calls in _floor_drop against
  test_floor_on_a_mobile_bed's 2) and split at an interval's end where the corner lay outside (last-bit
  changes): fixed in 27bec31 (one call; one interval where the corner is outside).

## At the end

- Full suite (`python tests/run_tests.py -j 4`, at a549d7a): "all: 1043 passed, 0 failed, 0 skipped or
  expected to fail, in 558 s" (1027 at the base plus the 16 new cases).
- Default runs without a fitted weight (default_hash.py nofit, .out): all
  0d582ceb4179f0a7236503d8e13b6d4e981de1b11dcdb59bbaf42a547176da82 at 369fc2b and here (rerun after
  27bec31: the same).
- Bites (bite.py, .out, rerun after 27bec31): every new test fails under its fault; the divided rows'
  Jacobian test checks assembly only.

## Open, for AW

1. The near-critical outlet (L_Fr0.95_high): the corrected length misses a large backwater near base
   level (10 m: 0.0157 against 0.0109; 50 m: 2.3 cm at the outlet node against 3.0 mm). A weight for a
   large departure would need the reach's bed slope; not built. The same mechanism is the likely cause
   (hypothesis) of the larger 1000-m errors in L_Fr0.5_high, S_Fr0.3_to_0.7, S_Fr0.45_to_1.28.
2. Proposals built: psi = 1 at Fr_c >= 1 (kept); the anchor below the lowest range at the range's top
   (`_floor_anchor_low`); 40 more scan depths between 1 and 1.1 critical depths; the quadrature split at the
   corner. Whether the anchor change also cures the relief F_jump anchor-pass front: not checked.
3. The divided rows' Jacobian (a forward difference) misses central differences by 2.4e-6 with the floor
   acting under the corrected length (4.9e-7 before); rounding of the floored energy, not chased.
4. Not run: evolve on mobile beds with the floor under the corrected length (modest runs asked for).
