STATUS: COMPLETE

# One section below every node, felt by its Froude number

Worktree `/home/awickert/models/FluvTree-junctions`, branch `feature/junctions`, from 6b1a714. Run every
script from the worktree root: `PYTHONPATH=src:tests /home/awickert/anaconda3/bin/python
docs/analysis-section-below/<script>`. "Before" numbers come from a copy of 6b1a714 (`git archive HEAD`)
in the session scratchpad, run the same way from its own root.

## Commits (branch feature/junctions, local)
- f0faf26 Froude fade at base level and below a tributary's end (`froude_fade_width`), with tests.
- efad04b The face below a tributary's end carrying the section below it (reverted by 33d1c38).
- f479e4f Face rule "law": the step from the cell above by its share of the discharge (Term 3).
- 33d1c38 Revert of efad04b (ill-posed on a mobile bed, see below).
- (the commit of these notes and scripts)

## Design (as built)

### The fade (`froude_fade_width`, `_fade_weight`, `_fade_table`, `_felt`, `_energy_raw`)

A level offered from below gives the section at a reach's lower end the depth h_L. With E the
section's specific energy (all of its velocity head) and x = dE/dh (1 - Fr^2 in a rectangle):

    E_felt(h_L) = E(h_L) - integral over [h_L, top] of (w(x) - x) dh
    w(x) = max(x, 0)                                  (froude_fade_width delta = 0, the default)
    w(x) = (x + delta)^2 / (4 delta) for |x| < delta, as at 0 outside   (delta > 0)

so dE_felt/dh_L = w(x(h_L)): continuous in value and slope. At delta = 0 the integrand is
max(-dE/dh, 0); in a rectangle E_felt = E(max(h_L, h_c)). "top" is the first depth above h_L
with x >= delta: the integral runs over the range of depth that holds h_L and not over ranges above
it. The note's general form integrates to infinity; that form is ILL-POSED in a section with a
second range (see "Two ranges" below) and is not what is built. In a section with one range (every
rectangular channel in bank, every case of the confluence suite) the two are the same.

The friction slope of that section is taken at

    h_s(h_L) = h_L + integral over [h_L, top] of (1 - dw/dx) dh ,

max(h_L, h_c) in a rectangle at delta = 0 (the depth on the subcritical branch that has the felt
energy, as the brief asks). Why this form: dw/dx is the mean, over the same even spread of local x
that gives w, of the indicator of the subcritical branch, whose integral in the ideal form is
max(h_L, h_c); so h_s is the ideal depth smoothed by the same spread, continuous in h_L, equal to
h_L wherever x(h_L) >= delta, and the friction slope S(h_s) is that of a depth
the section can hold. With delta > 0, E(h_s) is not exactly E_felt (they differ by O(delta^2 h)):
the energy is the note's, the depth only says where the friction is read.

How it is computed: x by central differences over 1e-3 and 2e-3 of the depth, extrapolated
(Richardson; first built with one difference over 1e-5 of the depth, whose rounding noise of about
1e-11 put noise of 1e-4 into the coupled Jacobian through the critical depth's dependence on the
width: 8.0e-05 -> 1.0e-06 in the sand-Y check) on 241 depths from 0.05 to 20 critical
depths (in bank), its crossings of delta and -delta by bisection (60 halvings), the bank height as one
more bound (x can step there); intervals between bounds are "felt in full" (x >= delta), "not felt"
(x <= -delta: the integral is E(lo) - E(hi) exactly) or "band" (16-point Gauss). Kept per section
until the section changes (`_fade_kept`). Where x(h_L) >= delta, E_felt = E(h_L) and h_s = h_L to
the bit.

With the floor (`stability_floor`) the section's energy is the node's floored energy at h_s, raised by
E_felt - E(h_s) (zero in a rectangle at delta = 0).

### Where it acts
- `_boundary` (a water level given at base level): the outlet node's section at the level, felt
  (`_base_level_felt`); `_fitted_outlet` and `_base_level_section` (with `_outlet_fit`) take h_s.
- `junction="level"`: `_ends_below` is the section below each tributary's last node, at the trunk's
  first node's depth, felt; `_junction_below` / `_junction_rows` use it (lam = h_s / S_v in the
  fitted weight; derivatives by forward differences of the whole composition).
- The sediment face below each tributary's last node (item 3): BUILT (efad04b), MEASURED ILL-POSED,
  REVERTED (next commit). As built: with `junction="level"`, the section below (`_end_cells`) stood as
  the cell below in `_faces` (share 1; the reach's fitted weight the flow's; derivatives to node m
  through h_m and to node t through its banks and width; Jacobian to 1.6e-6). See "The face below a
  tributary's end" in the checks. The faces are again as before this work under either rule
  (`_face_slope`, which only the rule "section" reads, takes the trunk's energy level).
- The wet-dry face (Term 3), rule "law" everywhere: the weight of the step from the cell above is
  multiplied by q = Q_u / Q_i (at most 1; 1 where node i has no discharge), the rest going to the
  step to the cell below: wa -> q wa, wb -> wb + (1 - q) wa. q = 1 exactly along a reach of one
  discharge, so nothing changes there to the bit; as Q_u -> 0 the face goes to the form at a head
  (a taken as b), which is also its value at Q_u = 0. Weights depend on the discharges alone: no
  new Jacobian terms.

## Proposals (choices of mine, one line each)
- Name and default: `froude_fade_width=0.0`; allowed 0 <= froude_fade_width < 1 (at 1 the band reaches Fr = 0).
- The friction depth h_s by the integral of 1 - dw/dx (above).
- Grid of the fade table: 0.05 to 20 critical depths, 241 points, 60 bisections (as `_floor_table`).
- Finite-difference steps: 1e-7 of the depth, forward (as `_section_with_partials`).
- The integral over the range that holds h_L (not the note's to infinity), for two ranges.
- The wet-dry face (Term 3): the step from the cell above weighted by q = Q_u / Q_i (form C below).
- Test tolerances: rows 1e-9 m; felt energy against the closed form 1e-10 m, its slope against w
  1e-5 (a kink of 3/h_c at h_c); Term 3 the limit 1e-6 relative.

## Checks (commands from the worktree root unless said; outputs beside the scripts)

### Baseline and default unchanged
- Suite on a copy of 6b1a714: `all: 643 passed, 0 failed` (`baseline_suite_output.txt`).
- Three mobile-bed runs with discharge everywhere and the default junction rule (`mobile_runs.py`,
  gravel 20 x 50 yr, sand 20 x 5 yr, sand Y 10 x 25 yr), against the copy of 6b1a714
  (`mobile_runs_compare_output.txt`): with the fade and the face (before the Term 3 change) and
  with all of it, identical to the bit in thalweg, floodplain, width and depth, the same parts
  (20, 22, 13).

### The fade itself (`fade_check.py` -> `fade_check_output.txt`)
Against the note's closed form for a rectangle (scipy quad), tributary 0's section (q 1.6 m2/s,
h_c 0.639142 m, E_c 0.958713 m), froude_fade_width 0, 0.1, 0.3, both hydraulics forms, h_L from 0.4 to
2 h_c: largest |solver - closed form| 8.0e-13 m; dE_felt/dh_L by central difference equals w(x) to
the printed 6 digits on both sides of the band; across 0.9 to 1.1 h_c in steps of 1e-4 h_c the
slope changes by at most 3.00e-04 per step (curvature 3/h_c times the step: no jump in value or
slope). The note's example, trunk at 0.392 m: E(0.392) 1.2416 m, felt 0.9587 m at h_s 0.6391 m
(froude_fade_width 0; 0.9584 at 0.1, 0.9555 at 0.3: lower by delta^2 h_c / 18 = 3.6e-4 and 3.2e-3 m).

### Two ranges: the note's general form is ill-posed (`two_ranges.py` -> `two_ranges_output.txt`)
TWO_MILD of tests/test_fixed_channel_flow.py (Froude 0.9 in bank, banks 1.2 h_c, valley 5,000 m,
level 1.05 h_c): the outlet's section has a range of falling specific energy below h_c (0 to
0.46722 m) and a second one just over the banks (0.56097 to 0.61215 m). With the integral to
infinity (the note's Eq. general, as first built), the subcritical level h_L 0.49058 m is felt
as 0.616055 m against E(h_L) 0.702466 m (-0.0864 m), and the flow solve without the floor no longer
converges: the suite's `test_flow_between_the_two_ranges_is_as_without_the_floor` FAILED (`all: 651
passed, 1 failed`). With the integral over the range that holds h_L (built): felt = E(h_L), the
solve converges, the test passes. The price, measured: an offered depth crossing the foot of the
upper range, 0.56097 m (0.3 mm over the banks), is felt as 0.722929 m just below it and 0.636518 m
just above (h_s 0.56097 -> 0.61215 m): a step of 0.0864 m. No form is both continuous and equal to
E(h_L) on both subcritical branches, because E falls across the upper range. Recommended: keep the
local form (a section whose floodplain flows fast and shallow just over its banks is the only place
it steps, and the step is the physical choice between two controls); if AW wants no step at all,
the alternative is the floor's device, the same drop applied to the node's own energy, so that it
cancels within a reach of one section (not built: it puts the fade on every node).

### The confluence matrix (`matrix_fade.py before|after`, `summarize_matrix.py` -> `summary_matrix_output.txt`)
junction="level", floor + fit, 64 regime combinations x 2 ratios x 3 spacings, two starts each;
"before" on the copy of 6b1a714, "after" on this branch (froude_fade_width 0). References: the stage rule
(which already holds the tributary's junction section at no less than its critical depth:
`ref_checks_fade.py` -> `ref_checks_fade_output.txt`: sub+sub>sup_4:1, reference trunk depth at
its first node 0.4672 m, tributary 1's h_c 0.6391 m, junction depth 0.6391 m, its last reference
node 0.7196 m held against 0.9479 m with a pure stage rule; sup+sup>sup_4:1, 0.3028 m, 0.6391 m
held against 1.7743 m) and the energy rule; neither is an outside model. A separate "critical-depth" reference
was not needed: the stage reference is it.
Pasted (counts: one answer / far within the single-reach tolerance 0.05, 0.03, 0.01 / runs; largest far
and all-node relative errors, with case, reach and x of the all-node one):
```
  vs stage  before 1:1  dx 1000: 64/64/64 far 0.0099 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx  100: 64/64/64 far 0.0001 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx   10: 64/64/64 far 0.0000 all 0.1921 (sub+sub>sm_1:1, m, 14990)
  vs stage  before 4:1  dx 1000: 64/64/64 far 0.0426 all 0.2955 (sup+sub>sup_4:1, m, 10000) | dx  100: 64/64/64 far 0.0046 all 0.3263 (sub+sub>sup_4:1, t1, 9900) | dx   10: 64/64/64 far 0.0012 all 0.5496 (sup+sub>sup_4:1, t1, 9990)
  vs stage  after  1:1  dx 1000: 64/64/64 far 0.0099 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx  100: 64/64/64 far 0.0001 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx   10: 64/64/64 far 0.0000 all 0.1921 (sub+sub>sm_1:1, m, 14990)
  vs stage  after  4:1  dx 1000: 64/64/64 far 0.0148 all 0.2955 (sup+sub>sup_4:1, m, 10000) | dx  100: 64/64/64 far 0.0012 all 0.2955 (sup+sub>sup_4:1, m, 10000) | dx   10: 64/64/64 far 0.0001 all 0.2955 (sup+sub>sup_4:1, m, 10000)
  vs energy before 1:1  dx 1000: 64/64/64 far 0.0099 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx  100: 64/64/64 far 0.0001 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx   10: 64/64/64 far 0.0000 all 0.1921 (sub+sub>sm_1:1, m, 14990)
  vs energy before 4:1  dx 1000: 64/64/64 far 0.0426 all 0.3481 (sup+sub>sup_4:1, m, 10000) | dx  100: 64/64/64 far 0.0046 all 0.3481 (sup+sub>sup_4:1, m, 10000) | dx   10: 64/64/64 far 0.0012 all 0.5496 (sup+sub>sup_4:1, t1, 9990)
  vs energy after  1:1  dx 1000: 64/64/64 far 0.0099 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx  100: 64/64/64 far 0.0001 all 0.1605 (sub+sub>sup_1:1, m, 10000) | dx   10: 64/64/64 far 0.0000 all 0.1921 (sub+sub>sm_1:1, m, 14990)
  vs energy after  4:1  dx 1000: 64/64/64 far 0.0148 all 0.3481 (sup+sub>sup_4:1, m, 10000) | dx  100: 64/64/64 far 0.0012 all 0.3481 (sup+sub>sup_4:1, m, 10000) | dx   10: 64/64/64 far 0.0001 all 0.5160 (sub+sup>sup_4:1, t2, 9990)
  F1       sub+sub>sup_4:1  dx  100 t2 | before: end 0.402885 m (ref 0.406313), all-node 0.0084, far 0.0000 | after: end 0.402885 m (ref 0.406313), all-node 0.0084, far 0.0000
  F2       sup+sup>sup_4:1  dx   10 m  | before: end 0.392243 m (ref 0.302761), all-node 0.2955, far 0.0000 | after: end 0.392243 m (ref 0.302761), all-node 0.2955, far 0.0000
  F2       sup+sup>sup_4:1  dx   10 t1 | before: end 0.831463 m (ref 0.536581), all-node 0.5496, far 0.0000 | after: end 0.497461 m (ref 0.536581), all-node 0.0729, far 0.0000
  F3       sub+sub>sub_4:1  dx   10 t1 | before: end 0.814513 m (ref 0.812374), all-node 0.0026, far 0.0000 | after: end 0.814513 m (ref 0.812374), all-node 0.0026, far 0.0000
  shallow  sub+sub>sup_4:1  dx  100 t1 | before: end 1.271175 m (ref 0.958424), all-node 0.3263, far 0.0046 | after: end 1.051209 m (ref 0.958424), all-node 0.0968, far 0.0006
  shallow  sub+sub>sup_4:1  dx   10 t1 | before: end 1.052715 m (ref 0.792978), all-node 0.3276, far 0.0012 | after: end 0.811253 m (ref 0.792978), all-node 0.0230, far 0.0000
  shallow  sub+sub>sup_4:1  dx 1000 t1 | before: end 1.057784 m (ref 1.014568), all-node 0.0426, far 0.0426 | after: end 1.025524 m (ref 1.014568), all-node 0.0108, far 0.0108
```
Measurement: all 384 level runs reach one answer from two starts, before and after. 4:1 against the
stage reference: largest far error 0.0426 / 0.0046 / 0.0012 -> 0.0148 / 0.0012 / 0.0001 on 1,000 /
100 / 10 m; largest all-node 0.2955 / 0.3263 / 0.5496 -> 0.2955 on all three, the trunk's first node
of sup+sub>sup_4:1 (F2). 1:1 unchanged. Named cases: F1 unchanged (0.0084, fixed before by the level
rule); F2's trunk node unchanged (0.392243 against 0.302761 m), F2's tributary 1 on 10 m 0.5496 ->
0.0729; F3 unchanged (0.0026); the shallow trunk, tributary 1: 100 m 0.3263 -> 0.0968 (last node
1.271175 -> 1.051209 m, reference 0.958424), 10 m 0.3276 -> 0.0230 (1.052715 -> 0.811253, reference
0.792978), 1,000 m 0.0426 -> 0.0108.

### The wet-dry face, Term 3 (`term3_candidates.py` -> `term3_candidates_output.txt`)
The sequence of docs/analysis-zero-discharge-limits/term3_check.py (gravel reach, nodes above node 5
at f times the discharge): load at the face below node 5 over node 5's own.
```
before   present  Qc_face / Qc_i at f = 1: 0.9776, 0.001: 42.74, 1e-06: 285.2, 1e-09: 1498, 1e-12: 7346, 0: 1.59e+09
before   bounded  Qc_face / Qc_i at f = 1: 0.9733, 0.001: 7.09, 1e-06: 7.31, 1e-09: 7.313, 1e-12: 7.313, 0: 17.85
branch   present  Qc_face / Qc_i at f = 1: 0.9776, 0.001: 0.9902, 1e-06: 0.9809, 1e-09: 0.9808, 1e-12: 0.9808, 0: 0.9808
```
Candidates: (A) the bounded ratio for every quantity (`_face_ratio = "bounded"`, in the code
already): finite, but 7.3 times the cell's load in the limit and 17.85 at f = 0 (a dry cell's slope
is written 0 where its limit is the bed slope); (C) the step from the cell above weighted by
q = Q_u / Q_i: 0.9808 in the limit and at f = 0 (the face of a head), continuous at the limit.
What each does elsewhere, measured:
- Mobile runs with discharge everywhere (`mobile_runs.py`, `mobile_runs_compare_output.txt`):
  (C) identical to the bit in all three; (A) gravel thalweg 7.13e-02 m, width 1.39e-01 m; sand thalweg
  7.01e-01 m, width 3.86e+03 m, depth 6.71e-01 m, parts 22 -> 20; Y thalweg 1.57e-02 m, width
  9.74e+00 m.
- Suite: (A) as the default (a copy of 6b1a714 with `_face_ratio = "bounded"`):
  `all: 635 passed, 8 failed` (`suite_bounded_ratio_output.txt`, the eight named there); (C) on this
  branch: `all: 657 passed, 0 failed`.
(C) is finite at the limit and keeps every test: built as the rule (commit f479e4f). (A) moves
eight tests and is not built (it stays an option of `_face_ratio`, as it was).
Interpretation (hypothesis): C is the head's face reached continuously, which is what a cell above
that carries no water is; it does not cure the slope written 0 at a dry cell (term (b) of the
zero-discharge notes) because with q = 0 that slope no longer enters.

### Jacobians (`jacobians.py` -> `jacobians_output.txt`; on the final code, after the revert; the
flow rows are unchanged by the revert)
`_energy_rows` (every column) and `_system` through `_reduced` (z_t, z_f, h of the last two nodes of
each tributary and the first two of the trunk) against central differences, junction="level",
froude_fade_width 0 and 0.1, none / floor / fit / floor+fit, plain and scaled: on the gravel Y 4:1
(width held) with the trunk's first node at 0.6, 0.98, 1.03 and 1.5 of tributary 0's critical depth
(below, in, in and above the band of 0.1), and on the sand Y (width on its law) at 0.9, 0.98, 1.5.
Largest |J - C| / largest |C| over 112 lines: energy rows 2.3e-06; coupled system 3.6e-06 (gravel Y),
1.6e-06 (sand Y); the tributaries' last nodes' energy rows and the sediment rows of the junction
nodes no larger. (The sand Y's 0.6 was dropped: there the trunk node's sediment residual is of
order 1e7 m and the central difference loses its digits; see the test below.)

### The face below a tributary's end (item 3): ill-posed as built (`face_runaway.py` -> `face_runaway_output.txt`)
The sand Y of sand_y.py (8,000 + 4,000 m3/s, supply twice the larger tributary's load at each head,
Xi 1, fast banks), level rule, defaults, 25-yr steps. With the fade alone (f0faf26) tributary 1's
last node aggrades with the node above it: thalweg 16.697 -> 21.534 m, width 894 -> 2,578 m in 8
steps. With the face carrying the section below (efad04b) the same node scours: 15.803 -> 9.988 m
(7.4 m below the trunk's first node's 18.386 m), narrowing 715 -> 170 m and deepening 5.44 -> 17.78 m,
while the node above aggrades to 26.78 m; the ninth step then does not finish (more than 3,200 calls
of `_system`, parts halving; measured with a counter, `sy5` in the session's scratchpad). Its
Jacobian at the state before that step is right (largest relative miss 4.4e-06 in the junction
columns), so the stall is the state, not the derivatives.
Mechanism (hypothesis, consistent with the numbers): the section below has node t's channel width
at the trunk's depth, held by the trunk (and at no less than node t's critical depth by the fade).
When node t's channel narrows, that section's velocity, friction slope and load rise with nothing to
lower its depth, so more leaves the cell than arrives and it deepens; a deeper, narrower cell narrows
on (the width law), and the face below it carries more. Along a reach the cell below responds to the
cell above; this section does not. Under the energy rule the cell below is the trunk's first node,
whose depth and width are its own.
Recommended alternative (not built; AW's decision): the face below a tributary's end takes the
flow's slope only, as the level rule's NOTES had it, S_face = (level_t - z_t[m] - E_felt) / L =
psi S_t + (1 - psi) S_v, with the hydraulic radius and widths carried as before (to the trunk's first
node by the tributary's share); or the section below with the depth of node t's channel at the trunk's
water surface measured from node t's own thalweg where that is deeper (not hanging), so that it
answers to node t's bed.

### The sand Y on 2-km nodes, level against energy (`sand_y.py` -> `sand_y_output.txt`; before: `sand_y_before_output.txt`)
On the final code: one part per step under both rules; budget relative difference 8.0e-11 (energy),
8.3e-11 (level). Level minus energy after 250 yr, defaults: thalweg largest 1.8172e-01 m (segment 1,
x 58,000 m), floodplain 2.1114e-01 m, width 7.1236e+01 m, depth 1.4214e-01 m; with floor + fit
1.7218e-01, 1.9869e-01, 6.0182e+01, 1.2995e-01. Every printed line is the same as on 6b1a714: the
sand Y is subcritical (Froude about 0.2) and the fade does not act there. Not judged.

### A tributary building into a deeper trunk, refined (`junction_refine.py` -> `junction_refine_output.txt`)
Sand Y, tributaries of 11,500 and 500 m3/s (the smaller supplied at 3 times its load, so that it
aggrades towards the trunk), 200 yr, cells of 4, 2, 1, 0.5 km, width on its law, defaults. Rise of
the smaller tributary's thalweg [m] at 1, 3, 10, 30 km above the junction:
```
level  4 km 4.6159 4.6394 5.5846 10.4743 | 2 km 3.5767 3.3509 4.8964 9.6510 | 1 km 3.2788 3.4796 4.8958 9.6601 | 0.5 km 3.0171 3.4634 4.8958 9.6654
energy 4 km 3.9942 4.0561 5.1748  9.8145 | 2 km 3.7543 3.5250 5.0489 9.7582 | 1 km 3.3930 3.5905 4.9933 9.7282 | 0.5 km 3.0991 3.5423 4.9651 9.7137
```
(1 km above on 4-km cells is the last node's value, 2 km above.) Less the 0.5-km value, 1 km above:
level 1.5988, 0.5596, 0.2617 (ratios 2.86, 2.14); energy 0.8951, 0.6552, 0.2939 (1.37, 2.23). 10 km
above: level 0.6888, 0.0006, 0.0000; energy 0.2097, 0.0838, 0.0282. Parts: level 56, 40, 40, 40;
energy 40 at every spacing.
Measurement only. Answer to the question asked: no, the bed 1 km above the junction is not
independent of the cell size under either rule (it still moves by 0.26 to 0.29 m from 1 to 0.5 km,
about first order); 10 km above, the level rule is independent of it to 6e-4 m from 2 km cells on and
the energy rule is not (0.08 m at 2 km, 0.03 at 1 km).

### The mobile Y on 10-m nodes (`mobile_y10_probe.py` -> `mobile_y10_probe_output.txt`)
The case on which the level rule's coupled system was refused (docs/analysis-junction-level, a
negative face slope; the refusal was removed before this work): the confluence suite's gravel Y,
sub+sub>sup 4:1, on 10-m nodes, mobile bed, width held, the harness's supply of 1 m3/s at each head,
floor + fit. With 10-km reaches (3,000 nodes) 4 steps of 0.05 yr did not finish in 30 minutes; with
1-km reaches (300 nodes) one step of 0.001 yr does not finish within 100 s, with 1,280 to 1,980
calls of `_system`, on 6b1a714 with the level rule, on this branch with the level rule, and on this
branch with the energy rule alike. So no runs, parts or budget can be reported for it: it does not
stop any more, it does not advance, and that is the case (supply and spacing), not the junction rule.
Not diagnosed further.

## Tests (`tests/test_section_below.py`, 10 after the revert; subsets flow and dynamic)
Each reads the quantity its change acts on:
- `test_the_energy_head_felt_is_the_notes` (x4: plain, scaled; delta 0, 0.1): E_felt against the
  closed form (quad) below, in and above the band, its slope against w(x), and E_felt = E(h_L),
  h_s = h_L to the bit above.
- `test_a_tributary_above_a_shallow_trunk_ends_on_its_critical_depth` (x2 forms): the level rule's
  row of tributary 0 written from single sections at its critical depth, at the solution (1e-9 m).
- `test_a_water_level_below_critical_at_base_level_is_felt_at_critical_depth` (x2 forms): the
  outlet row written the same way (1e-9 m).
- `test_the_width_of_the_fade_is_checked`.
- `test_the_face_below_a_cell_whose_upper_neighbor_dries_is_finite`: Term 3's ratio between 0.5
  and 2 at f = 1e-6, and the same at 1e-12 as at 0 (rel 1e-6).
Bites, each commit's tests run on the code before it (copies in the scratchpad): the fade's tests on
6b1a714: 9 of 9 fail (the two row tests by value: rows 21.61 m (junction) and 0.792 m (outlet)
against 1e-9; the others for want of `froude_fade_width`/`_felt`); the face and coupled-Jacobian tests on
the fade commit: 4 of 4 fail; the Term 3 test on the face commit: fails.
Changed existing test: `test_identical_tributaries_give_the_energy_rule` (test_junction_level.py)
now uses a subcritical trunk (sub+sub>sub): with the trunk supercritical at its first node
(sub+sub>sup) the level rule now feels it at the tributaries' critical depth and the energy rule does
not, so the two differ (by 0.0020 m at the tributaries' last nodes on 1,000-m nodes) by design.

## Suites before each commit (copies of the committed trees in the scratchpad, `-j 5` or 6)
- f0faf26 (fade): `all: 652 passed, 0 failed` (first built with the general form: 651 passed, 1 failed,
  see "Two ranges").
- efad04b (face): `all: 656 passed, 0 failed` (with the face's 4 tests: the face's own load, and the
  coupled Jacobian x3, which bit on f0faf26: 4 of 4 failed).
- f479e4f (Term 3): `all: 657 passed, 0 failed`.
- 33d1c38, the revert of efad04b: `all: 653 passed, 0 failed`.

## Stretch: a supercritical arrival that sets the trunk (F2), options NOT built

Measured (matrix, stage-rule reference, `summary_matrix_output.txt`): the trunk's first node of
sup+sup>sup_4:1 on 10-m nodes sits at its own normal depth, 0.392243 m, against the reference's
0.302761 m (all-node error 0.2955, the largest of the 4:1 matrix after this work on all three
spacings); unchanged by the fade, as expected: no term lets an arrival reach the trunk's first node.

Can it be posed in this solver without a switch? The solver marches nothing: it holds one implicit
system in which every node has one row, the standard step of the reach below it, and the trunk's
first node's row is its own reach's. HEC-RAS's rule (compare the specific force of the upstream
sections and let the greater control) is a choice between two rows for that node: the trunk's own
standard step (subcritical, controlled from below) or a junction balance (controlled from above).
Options, with their costs:
1. A smooth weight between the two rows by specific force: row_m = (1 - s) R_own + s R_junction,
   s = a smooth function of (M_arriving - M_trunk_subcritical) / M. Costs: (a) R_junction needs a
   definition (energy-flux mean of the arrivals, or momentum: the sum of the tributaries' specific
   forces equals the trunk's, as the harness's "momentum" reference; the two give 0.2910 and 0.2692 m
   in the case above, so the choice moves the answer by 7 %); (b) M_trunk_subcritical is the
   conjugate (subcritical) depth's specific force, which the system does not hold as a variable at
   that node, so it must be computed from the trunk's state below (a second depth per node, or the
   conjugate of the solved depth, which is self-referential); (c) the width of the weight is a new
   model parameter (where a jump sits within one cell); (d) where s is between 0 and 1 the row is a
   blend of two equations that have no common root, so the node's depth is neither's: a jump
   smeared over one cell, which the floor and the fitted weight were not built for. A switch with
   a smoothed width is still a switch in effect: AW asked for none.
2. A momentum (specific-force) junction for every junction: the trunk's first node's row becomes
   sum of arriving M = M_m (with the tributaries' rows the level rule). One row, no switch; but on a
   subcritical confluence it replaces the trunk's own step with a momentum balance whose answer
   differs from the stage rule by tens of percent near the junction (docs/analysis-confluence-flow,
   section 4: 9 to 24 %), and it moves the trunk's jump where arrivals are supercritical
   (sup+sup>sub_4:1: up to 0.64 of the depth). It is a change of the junction physics, AW's call.
3. Leave the node and let the fade carry it: a supercritical tributary arrives at its own depth and
   its end feels the trunk's level only through w(x) = 0, so it is not drowned (F2's tributary 1 on
   10-m nodes: all-node error 0.5496 -> 0.0729); the trunk's first node stays at its own reach's depth
   and recovers within about 30 m (reference). Cost: one node of the trunk 30 % off where a
   supercritical tributary arrives into a supercritical trunk.
Recommendation: 3 now; if AW wants the trunk's first node right, 2 is the one with no switch, at the
cost stated.


## Is junction="level" ready to be the default? (`suite_level_default_output.txt`)
Measured: a copy of the final code with the constructor's default set to "level" (nothing else
changed): `all: 624 passed, 7 failed`, with tests/test_discharge_each_step.py not finished (stopped
by hand after 2 h 12 min; its fixture switches tributary 1 off, zero discharge, after two 20-yr
steps). The failures, by what they read:
- 3 raise by design: `junction="level"` with `_energy_form = "centered"` (test_face_sections x2,
  test_capacity_partition's Jacobian test, which sets the centered form).
- test_scaled_hydraulics (the switched-off tributary at no discharge): "does not converge at any
  length of step down to 19.8 s, and the flow is supercritical in 3 cells"; and the hang of
  test_discharge_each_step, the same fixture. NOT diagnosed.
- Channels formed at the junction: test_dynamic_confluence's cut-again test [3-200] and
  test_flow_after_edit: 4 channels formed against the expected 3.
- test_scaled_depth: stored bits of a thalweg after a run (199.21923826 against 199.21923821 m), a
  golden value of the energy rule.
(On the code with the face of efad04b the same copy gave `645 passed, 12 failed`, the switched-off
fixture raising in place of hanging, and 9 channels formed in place of 4.)
Not ready as the default: a tributary switched off does not run under the level rule. The rest are
tests written for the energy rule (a count of channels formed and a golden value) or for the
centered form.

## Not done
- The face below a tributary's end in a form that is well posed (item 3; see its section for the
  recommended alternative): AW's decision.
- The supercritical arrival (item 5): options only, above.
- The switched-off tributary under the level rule (a hang or "does not converge"): not diagnosed.
- The mobile 10-m Y: it does not advance under either rule (above); not diagnosed.
- A section with two ranges: the step at the foot of the upper range is reported, not removed.


## The refined junction at a held width (2026-12-06, main session; AW is in the static-width phase)

`WIDTH=fixed python junction_refine.py energy|level` (outputs `junction_refine_held_energy_output.txt`,
`junction_refine_held_level_output.txt`): the width held at the width law's balance at the start,
all else as in "A tributary building into a deeper trunk, refined". Every run takes its 40 steps in
40 parts. Rise of tributary 1's thalweg 1 km above the junction, less that on 0.5-km cells, for
4, 2, 1 km cells: energy 0.3640, 0.1985, 0.0870 m (ratios 1.83, 2.28); level 0.2287, 0.1400,
0.0674 m (1.63, 2.08). 3 km above, from 1 to 0.5 km: energy 0.0195 m, level 0.0001 m. With the
width on its law the 1-km differences were 0.2939 and 0.2617 m.
Measurement: at a held width the bed 1 km above the junction converges at about first order in the
cell size under both rules, and is a third to a quarter as far from the 0.5-km answer as with the
width on its law.


## The mobile Y on 10-m nodes, looked at (2026-12-06, main session; held width)

`mobile_y10_diag.py` (outputs `mobile_y10_diag_0.001_output.txt`, `mobile_y10_diag_0.0005_output.txt`).
The state it starts in: both tributaries (Froude 0.5; 160 and 40 m3/s in 100-m channels, banks
30 m) carry NO load at the start (Qc 0 at every node: the bed is below its threshold of motion),
and each head is supplied 1 m3/s; the trunk (Froude 1.3) carries 0.645 m3/s. The head cell holds
30 m x 100 m x 10 m = 30,000 m3 below its banks.
One step of 0.001 yr under a limit of 60 s: 7 parts, not finished; the least bank height is at
node 100, the head of tributary 1: 0.155 m of its 30 m left. One step of 0.0005 yr: runs, 3 parts,
20 s; bank height there 2.12 m.
So the case does not advance because a head cell on an immobile bed is being filled by its supply
within the step: the filling channel (`ChannelFilledError`, docs/analysis-channel-filling-literature),
set up by a supply that the harness gives to beds that do not move. It is not a matter of the
junction or of the 10-m nodes. A mobile confluence on 10-m nodes with beds that move and supplies
that the channels carry has NOT been run.
