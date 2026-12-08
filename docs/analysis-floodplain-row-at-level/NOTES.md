# The floodplain's row at a water level (option B of docs/analysis-creek-backflow/NOTES.md)

STATUS: COMPLETE

Branch feature/floodplain-row-at-level (worktree ~/models/FluvTree-mouth-row), from feature/dynamic-width
at 369fc2b. Asked (AW, 2026-12-08, option B): give the floodplain of the last node above a water level
its own energy row ending on that level, as the channel's row does, since both parts share one water
surface there.

## What now exists

Option B is built, with exact Jacobians, in the plain and scaled forms, with the modal weight and the
floor per part, behind a switch, `_floodplain_level_row` (class attribute), OFF by default: measured
on the light Y and Beaver Creek alone it removes most roots with the water surface below the level
(31 of 220 converged solves before, 9 of 169 after) but NOT the roots with phi > 1 (48 before, 38
after), and its solves fail where the level section's floodplain flow passes through zero (every one of
28 solves on the light Y, level junction, at +0.5 m). Issue #2's two solutions remain. Proposal: keep
it off (section 6).

## Log (newest at the end)

- 2026-12-08: started. Baseline hashes at 369fc2b (default_hash.py -> hash_before.out):
  A 05c622170c1a0f0502d924ffc8a50bf0e97907325b02c2291f10af95500cc068 (defaults, two flows at normal flow),
  B 16c7008011335f3733c8152a4a8b5bd5c19786eba7412131f4497c791605d825 (divided level junction, divided scaled,
  two flows energy junction at normal flow), C 77a6f962887b491ffce90d0a3d7b9cae68d1a83a7ec1a57012ab3c3c9ba19f8e
  (two flows with a water level: would move with the switch on).
- First build (condensed, trapezoid weight): failed; three dead ends measured (section 2).
- Final build: the section's split carried as an unknown in Newton, the split's weight on the
  level row, the start from the divided split; measurements (section 3); switch off.

## 1. Design as built (each a proposal for AW)

Where it acts: every reach that ends on a level, the outlet's reach with a water level at base level
and, under junction="level", each tributary's last reach (node t to the section of t's own on the
trunk's thalweg under the trunk's water surface). Normal flow at base level and the energy junction
keep their rows.

1. THE ROW (`_level_terms_two`). The floodplain of the reach's upper node u gets
       z_t(u) + l_f(u) - (z_t,low + h_L + c s_v |s_v|) - L ((1 - psi_s) S_f(u) + psi_s s_v |s_v|) = 0 ,
   s_v the level section's split (its sigma), h_L the level's depth there, c = (K_f / A_f)**2 / 2g at
   the section, psi_s the split's weight on the section (`_split_pair` of the split lengths of u and
   of the section; 1 where u is in bank).
2. WHAT CLOSES THE COUNT: the section's split s_v is a state, which this row sets; the channel's row of
   the same reach ends on the section at that split (Q_c,v = Q - K_f,v s_v, `_felt_two(..., sig=s_v)`)
   in place of the divided channel's split there. One row, one unknown; the head's split condition
   stays. Reason: the split relaxes DOWNSTREAM (docs/analysis-two-flow/NOTES.md, decision 2), so the
   section's split is where its relaxation ends, and the level fixes the water surface alone. The
   literal B of the creek-backflow notes (both rows end on the section at the divided split; the
   head's split dropped) was measured and fails (section 2a).
3. IN NEWTON (`_flow_once_two`) the sections' splits are unknowns, after sigma (the rows return 2 n + k
   rows; `_level_ends_two` orders them: each tributary's last, then the outlet), started from the
   divided split at the section (`_level_start_two(divided=True)`). ELSEWHERE (`_energy_rows_two` with
   n values of sigma: the tests, the modal weights, the reports) the row is solved for s_v in closed
   form and the Jacobian taken through it by the implicit function (condensed). At a converged state the
   two are the same rows (a test).
4. THE SECTION'S VELOCITY HEAD SIGNED (c s_v |s_v|): for s_v >= 0 the floodplain's own, as the
   channel's; for s_v < 0 the sign keeps the row monotone in s_v, one root. With c s_v**2 the row has no
   root for R < 0 and a second, reversed one for R > 0 wherever c > L psi_s, which holds on the light Y
   (c 64 to 75 m against L/2 = 50 m; c_vs_a.py -> c_vs_a.out).
5. WEIGHT: the split's own weight psi_s on the section in every mode (constant, fitted, split weight,
   modal, floor per part). The trapezoid was tried first and fails (section 2b).
6. FADE AND FLOOR: the floodplain feels the level in full (no Froude fade, no floor at the section);
   the channel keeps its own fade and floor at the section, now at its split s_v. Measured: the
   floodplain's Froude number at the sections is at most 0.221 at every root with phi <= 1, and 0.668
   at one root with phi 23 (measure.out).
7. NOT WRITTEN: the coupled system of evolve (refused with a ValueError when the switch is on and there
   is a level section: s_v is not a column there). The energy junction: section 4.

## 2. Dead ends (measured)

a. THE LITERAL B (b0.py -> b0.out; scratch rows, trapezoid, fit None, Jacobian by differences): both
   rows end on the section at the divided split, every reach's floodplain row its own (each
   tributary's own into the trunk under the energy junction), no head's split. Continuation in base
   level: level junction, at +1.00 m phi at the outlet -3.562, min Q_c -483.080 m3/s, the outlet's
   water surface 0.0910 m below the level; condition numbers up to 1.08e+09 (+0.60 m). Energy junction
   phi9 4.444 at +1.00 m, condition up to 3.20e+10. The creek alone: one root from five starts at
   +0.50 m (phi4 0.934), then no convergence from +0.75 m (condition 6.54e+05 to 2.12e+09). As
   expected from the split's growth upstream (decision 2 of docs/analysis-two-flow).
b. THE TRAPEZOID ON THE LEVEL ROW: where u is in bank, its sigma is a ghost (the water surface's
   slope over the reach above), and the trapezoid then asks the section's floodplain to carry minus
   that slope: Beaver Creek alone at +0.00 m started with s_v = -0.045 (the section's floodplain
   flowing out of the level) and Newton stalled (max |G| 0.35). (A scratch run on that intermediate
   build, not committed.) With psi_s (1 there) the section takes
   the reach's own drop.
c. CONDENSED IN NEWTON (s_v solved in closed form inside the rows): ds/dR = 1 / (2 (c + L psi_s) |s_v|)
   is infinite at s_v = 0, and on the light Y (level junction, fit None) the creek's section's split
   fell from 3.763e-03 (+0.30 m) toward zero (5.079e-05 at +0.40 m) and the next level failed
   (cont.py on that intermediate build, scratch, not committed). Carried as an unknown, s|s| is C1
   and Newton crosses zero.
d. NEWTON STARTED AT s_v = 0 (the closed form where the level meets u's water surface exactly, the
   creek alone at +0.00 m) has dF/ds = 0: the linearized row then forbids any change of the level of
   u's floodplain, and Newton does not move. Started from the divided split.

## 3. Measurements (measure.py -> measure.out; summary.py -> measure_summary.out)

The light Y (level and energy junction, +0.50, +0.75, +1.00 m) and Beaver Creek alone (+0.25 to +1.00
m), no floor, four modes (fit None split None; fit None split fitted; fit 10/3; fit 10/3 modal), six
starts (the solver's own; the divided channel's solution; h x 1.1, x 0.9, wavy; sigma x 3) and, for the
new rows, the old rows' root as a seventh. Counts (measure_summary.out; "clean": converged, phi in
[0, 1] at every wet node, Q_c >= 0, no last node's water surface more than 0.1 mm below its level):

| rows | solves | converged | max phi > 1 | water surface below its level | clean |
|---|---|---|---|---|---|
| old | 240 | 220 | 48 | 31 | 172 |
| new | 278 | 169 | 38 | 9 | 131 |

By case (pasted from measure_summary.out): the new rows converge in 0 of 28 solves on the level junction
at +0.50 m (old: 24 of 24, all clean) and 7 of 28 at +0.75 m (all 7 with phi > 1, none below the
level; old 23 of 24, 6 with phi > 1 and the water surface below); at +1.00 m 14 of 28, all 14 clean
(old 23, 17 clean). Energy junction (only the outlet changes): new 27, 28, 27 of 28 converged against
23, 23, 22 of 24; phi > 1 remains at +0.75 and +1.00 m (the creek's junction is not a level).

Roots with phi > 1 that remain under the new rows (pasted):
- light Y, level, +0.75 m, fit None: phi9 1.526 to 1.535, the creek's water surface 1.1 to 1.3 mm
  ABOVE the trunk's (old rows: phi9 1.298, 4.3 mm below), from every start.
- Beaver Creek alone, +0.25 m, fit None: phi4 2.099, s_v -2.385e-03 (the section's floodplain flowing
  out of the level), the outlet's water surface 0.7 mm above the level (old: phi4 1.537, 21.8 mm below).
- Beaver Creek alone, +1.00 m, fit 10/3, the solver's start: phi4 8.756, min Q_c -45.991 m3/s,
  s_v -2.148e-03, water surface 0.8 mm below the level (old: phi4 1.187, 0.2 mm below); from the old
  root: phi4 1.187, s_v +1.986e-04.
- Beaver Creek alone, +1.00 m, fit None, from sigma x 3: phi4 23.343, water surface 0.4917 m below.
Where the new rows help: Beaver Creek alone, +0.75 m, fit 10/3, the solver's start: old phi4 1.558
(3.0 mm below), new phi4 0.903 (the continued root of the creek-backflow notes).

phi at the creek's last node, light Y, +1.0 m, fit 10/3, the solver's start (phi9.py -> phi9.out):
level 0.834421 (old) and 0.834476 (new); energy 0.836016 and 0.836094.

ISSUE #2 (issue2.py -> issue2.out; the light Y at +0.5 m, modal weight, energy junction: only the
outlet is a level here). Two solutions remain: old, node 8 over its banks by 1.0455e-02 m (the solver's
start) and in bank by 5.0615e-03 m (the divided start); new, 1.0512e-02 m and in bank by 4.8820e-03 m.

Interpretation (HYPOTHESIS, not tested further): (1) the missing floodplain row at a level is what put
the water surface below the level (31 of 220 converged solves before, 9 of 169 after, those 9 all with
s_v < 0, the section's floodplain flowing out of the level, or under the energy junction's creek);
the roots with phi > 1
are circulations over the last reach (the channel up, the floodplain down) that free, lossless
transfer between the parts allows with or without that row, now closing through the section
(s_v carries them) instead of through a water surface below the level. (2) The failures at +0.5 and
+0.75 m on the level junction: the creek's section on the trunk's thalweg has K_f 23111 against K_c
1174 (c_vs_a.out), so its floodplain carries the creek's share at s_v of order 1e-4, and as the trunk
rises s_v passes through zero, where the row's derivative 2 (c + L psi_s) |s_v| vanishes: a root
there is singular and Newton does not reach it to 1e-9 m in 200 iterations. That is the row itself
(Q_f ~ (energy drop)**(1/2) over a deep, wide section), not its discretization.

## 4. The energy junction (proposal, not built)

Today the creek's floodplain row into the trunk's first node is 0.0596 of a discharge-weighted sum.
Proposal (C of the creek-backflow notes): give each arriving floodplain its own row into the trunk's
first node, with the trunk's first node's split carried per arriving reach or the head's split of
one tributary freed. Not built: the measurements above say the row at a level does not remove the
roots with phi > 1, and the energy junction's roots (phi9 2.969 at +1.00 m, fit None, new rows) are
of the same kind.

## 5. Tests, bites, defaults

tests/test_floodplain_level_row.py (103 cases): the Jacobian against central differences, condensed
and with the sections' splits as unknowns (light Y normal and +0.5 m, the harness band, the overbank
band, the energy junction at +0.5 m; plain and scaled; fit None and 10/3; delta 0 and 0.3; and with the
floor per part (fit None, the floor acting at a level's section) and the modal weight held): within
1e-6 of the largest entry (the explicit form measured within 5.04e-10 on a scratch sweep of the same
cases); the condensed split holds its
row and gives the same 2 n rows (an identity); `_felt_two` at the divided split given returns the same
floats as without it, and its derivatives in the split against differences in the fade's band; the old
root at +1.0 m (water surface 19.8 mm below the trunk's) is not a root of the new rows (its section's
split is negative and the creek's channel row is off by more than 1 mm); the +0.75 m result pinned
(new: the level kept, phi > 1 remains); off by default; refused in evolve.
Bites (bite.py -> bite.out), each fails tests: (1) the condensed chain through s_v left out: 28;
(2) the explicit column of s_v left out: 29; (3) the section at the divided split (the row not acting):
2 (the old root and the +0.75 m pin); (4) `_felt_two`'s dl/ds in the band left out: 62; (5) the row's
derivative through the split weight left out: 54.
Defaults (default_hash.py -> hash_after.out): A, B and C equal to 369fc2b's (the switch is off, so two
flows with a level are unchanged too). Suite: 1040 passed, 3 failed (test_floor_on_a_mobile_bed.py,
quadrature point by point); rerun, that file passes 9 of 9 here and the 3 pass at 369fc2b: the suite
ran while this branch's source file was swapped for a few seconds to split a commit (hypothesis for
the 3; not reproduced).

## 6. Proposals for AW

1. Keep `_floodplain_level_row` off: measured, B does not remove the roots with phi > 1 and loses
   convergence where the level section's floodplain flow passes zero.
2. The roots with phi > 1 are not from the missing row at the level alone (section 3, hypothesis):
   the next candidate is the transfer itself (F of the creek-backflow notes, an exchange with a
   momentum or energy cost), or a split bounded by construction (0 <= Q_f <= Q) rather than by a guard.
3. The energy junction: proposal C stays unbuilt for the same reason (section 4).
4. Issue #2 is not this freedom: its two solutions remain with the row at the outlet.
Observed, not chased: with the switch on, the floor per part and fit 10/3, the existing fitted floor's
dD/dQ_c (`_floor_part_fitted`) is 1.5e-4 off its differences at Q_c = -249.7 m3/s on the creek's
section of a perturbed state (0.40509803 against 0.40503835), which tests/test_floor_per_part.py's
level Jacobian test reads when the switch is on (1.2e-4 of its largest entry); the switch is off there.
