# Creek backflow: phi > 1 at the creek's last node under strong backwater

STATUS: COMPLETE (sections 1-8; nothing built in src)

Branch analysis/creek-backflow (worktree ~/models/FluvTree-creek-backflow), from feature/dynamic-width at
17e5ab0. Asked (AW, 2026-12-08, "Send an agent to chase" this): on the light Y
(docs/analysis-split-weight/y_test.py) with base level raised 1.0 m, phi at the creek's last node (9) is
2.60 (junction "level") and 2.71 (junction "energy"), found in docs/analysis-two-flow-level-scaled/NOTES.md.
phi > 1 means Q_c = Q (1 - phi) < 0: the creek's channel flows upstream there. Questions: (1) valid
solution or artifact; (2) is it physical (literature); (3) mechanism and proposals. No fix in src.

## Log (newest at the end)

- 2026-12-08: started.

## 1. Does it persist on 17e5ab0? (persist.py -> persist.out)

Flow alone (solve_flow, store=False, no floor), base level +0.5 and +1.0 m. Measured at +1.0 m, phi at
nodes 5-9 and Q_c at node 9 [m3/s]:
  level  fit 10/3, split None or fitted, depth None   phi9 0.834  Qc9 +0.982
  level  fit 10/3, depth modal (either split)          phi9 0.849  Qc9 +0.895
  level  fit None, split None (psi 1/2)                phi 5-9 [0.005 0. 0.131 0.638 1.955]  Qc9 -5.661
  level  fit None, split fitted                        phi9 0.833  Qc9 +0.989
  energy fit 10/3, split None or fitted, depth None   phi9 0.836  Qc9 +0.972
  energy fit 10/3, depth modal                         phi9 0.847  Qc9 +0.905
  energy fit None, split None (psi 1/2)                phi 5-9 [8.3e-05 0. 0.0116 0.272 2.970]  Qc9 -11.682
  energy fit None, split fitted                        phi9 0.835  Qc9 +0.978
At +0.5 m every case has 0.19 <= phi9 <= 0.41 and Q_c > 0.
So: the reversal at fit 10/3 is GONE on 17e5ab0 (there the fitted weight now always carries the split
weight, decision 4 of docs/analysis-depth-weight/BUILD.md; the 2.60 / 2.71 were the mirrored
floodplain weight). It PERSISTS under the old split with the constant weight 1/2 (fit None,
split_weight None): phi9 1.955 (level), 2.970 (energy). Every case with the split weight, and the
modal weight, gives phi9 0.83-0.85 at +1.0 m.
Also measured: in the two reversed cases the creek's water surface at node 9 is BELOW the trunk's at
node 10 (level 2.1277 vs 2.1475 m; energy 2.0536 vs 2.1462 m); in the others it is at or above it
(level 2.1472 vs 2.1472; energy 2.1572 vs 2.1469). Node 6 is in bank in every case (phi 0 there).

## 2. The rows at the reversed solution (rows.py -> rows.out)

friction_fit None, no floor, +1.0 m, Newton by `_flow_once_two` with the solve's settings.
Measured, junction "level", split_weight None (phi9 1.9547):
- max |G| over all rows 2.39e-14 m; Jacobian (scaled) condition 3.89e+02, least singular value 0.007
  (split weight: 5.16e+01, 0.058). The reversed state solves the rows as written to round-off.
- node 9: y 0.4408 m over the banks, ws 2.1277, channel energy z_t + l_c 2.1373, floodplain 2.1279;
  Q_c -5.661, Q_f +11.591 m3/s; S_c -2.043e-04, S_f +7.887e-06; K_c 396.1, K_f 4127.3.
  node 8: ws 2.1287, z_t + l_c 2.1313, Q_c +2.149, Q_f 3.781. Trunk node 10: ws 2.1475.
- the channel's energy RISES from node 8 to 9 (2.1313 to 2.1373 m), held by the channel row with a
  negative mean friction (Lc8 - Lc9 = -0.00596 = L (Sc8 + Sc9) / 2); the water surface has a minimum
  at node 9, below node 8 (by 1.0 mm) and below the trunk (by 19.8 mm).
- the floodplain row of reach 8-9: Lf8 - Lf9 = 0.00094 m = L (Sf8 + Sf9) / 2: a 1.02 mm drop of the
  water surface over 100 m drives 11.6 m3/s through K_f 4127 at node 9.
Junction "energy", split None (phi9 2.9699): max |G| 1.38e-11; node 9 ws 2.0536 against the trunk's
2.1462; Q_c -11.682, Q_f 17.612.
With the split weight (both junctions) phi9 0.833 / 0.835, Q_c +0.989 / +0.978; node 9's water surface
2.1475 / 2.1575 against the trunk's 2.1475 / 2.1473.

## 3. Starts, continuation, and the floodplain across the creek's last reach (starts.py -> starts.out)

Measured (split_weight None, fit None, +1.0 m), each converged to 1e-9 m unless said:
- level: from the solver's start phi9 1.9547; from h x 1.1 and h x 0.9, phi9 2.9515 (h differs by up to
  0.0926 m); from the split-weight solution, or its h with the divided split, phi9 0.4867 (h differs by
  0.0203 m); from sigma 0: no step taken (not converged). At least THREE roots of the same rows.
- energy: from the solver's start and h x 1.1, 0.9: phi9 2.9699; from the split-weight solution:
  phi9 -0.0675 (the floodplain at node 9 flowing UPSTREAM). At least TWO roots.
- continuation in base level (each solve from the last), phi9: level 0.244 (+0.50 m), 0.498 (+0.70),
  1.298 (+0.75), 2.951 (+1.00); energy 0.258, 0.711, 1.616, 2.970. ws9 - ws10 turns negative with the
  reversal (level -0.0043 m at +0.75; energy -0.0245 at +0.80). No jump between steps: the reversed
  branch is reached continuously from the in-bank-like state.
- the floodplain across the creek's last reach (no row of its own there):
  level: the creek's floodplain energy at 9 is 2.1279 m, the trunk's water surface 2.1475 m: its
  floodplain flow of 11.6 m3/s would have to climb 0.0196 m into the trunk. With the split weight:
  2.1476 against 2.1475.
  energy: Gf[10] is the discharge-weighted sum of the two tributaries' floodplain rows (w 0.0596 creek,
  0.9404 the larger tributary). Each term alone at the reversed root: the creek's floodplain row across
  9-10 is off by -0.0960 m, balanced by +0.00608 m in the larger tributary's. With the split weight the
  creek's term is off by +0.0064 m (larger tributary -0.00040).

## 4. Not a junction effect: Beaver Creek ALONE on a raised level (outlet_alone.py -> outlet_alone.out)

The creek alone (nodes 0-4; its outlet's channel row ends on the level, as the level junction's does;
the outlet node's floodplain has only the row of the reach above). friction_fit None, no floor.
Measured, solver's start, phi at the outlet node 4 and Q_c4 [m3/s]:
- split None: +0.20 m 0.667 (+1.975); +0.25 m 1.537 (-3.186); +0.50 m 2.865 (-11.060), ws4 0.1730 m
  BELOW the level given, floodplain energy at 4 0.1724 m below it; +0.55 to +1.00 m every solve fails.
- split fitted: from the solver's start phi4 2.830 (+0.75 m; Q_c4 -10.854, ws4 0.0527 m below the
  level), 4.579 (+0.90 m), -0.112 (+0.95 m); continued from the level before (each from the last),
  phi4 rises smoothly to 0.924 at +1.00 m and the outlet's water surface sits on the level (to 1e-4 m).
- fit 10/3 (the split weight carried): continued 0.924 at +1.00 m; from the solver's start 1.558
  (+0.75), 1.234 (+0.90), 1.187 (+1.00).
- fit 10/3, depth_weight modal: no root with phi4 > 1 seen (0.207 to 0.926); 6 of 21 levels fail both
  ways (+0.35, +0.60, +0.80, +0.85 continued; +0.35, +0.55, +0.60, +0.80, +0.85 from the start).
For comparison (rows.out): at the Y's node 9 under the split weight, K_f / (K_c + K_f) = 4441.2 /
(411.2 + 4441.2) = 0.915 and phi9 0.833; under the reversed root K_f / (K_c + K_f) = 0.912 and phi9 1.955.
So: the reversal is a property of the LAST NODE ABOVE A WATER LEVEL (outlet or level junction), not of
the junction; the split weight and the fitted weight change which root a start finds, but roots with
phi > 1 remain under both; the good root (continuation) has phi near the conveyance split and its
water surface on the level.

## 5. A line-search guard 0 <= phi <= 1 (guard.py -> guard.out; analysis only, nothing in src)

Trial states with Q_c < 0 or Q_f < 0 at a wet node refused in Newton's line search (rows made non-finite
on the instance), from the solver's start. Measured:
- the Y, +1.0 m, fit None, split None: level, not converged (19 iterations, phi9 stuck at 1.0000);
  energy, not converged (14, phi9 0.1243). Unguarded: 1.9547 and 2.9699, converged.
- the creek alone, split fitted (+0.75, +0.90, +0.95 m) and fit 10/3 (+0.75, +0.90, +1.00 m): every
  guarded solve fails; unguarded they find phi4 2.8304, 4.5785, -0.1120 and 1.5576, 1.2339, 1.1873.
  At fit 10/3 +1.00 m the spurious root's outlet water surface is only 0.0002 m below the level.
So a bound in the line search does not steer to the good root: Newton walks onto the bound and stops.
The good root exists at those levels (reached by continuation, section 4), so the failure is the
basin, not the absence of a root.

## 6. Literature (access labeled)

- Rowland, Dietrich, Day and Parker (2009), JGR Earth Surface, doi:10.1029/2008JF001073: tie channels
  between rivers and floodplain lakes (Middle Fly, Lower Mississippi, Birch Creek); "Bi-directional
  flow in these channels is common"; outflows from the lake scour the channel. ABSTRACT READ (OSTI
  record); whether the reversals follow rising and falling stage is not in the abstract (the search
  summary says so; not verified).
- Yan, Yuan, Tang, Xu, Liu, Whittaker and Gualtieri (2024), Water Resources Research 60,
  e2023WR036244: flume and model study of a confluence with a tributary floodplain. FULL TEXT READ
  (pdftotext). Its introduction: "changes during the hydrological year in the discharge ratio might
  result in the main channel flowing backwards into the tributary (Ford et al., 2020; Li et al., 2022)";
  its results: a separation zone with a reverse-flow zone and floodplain-driven secondary circulation
  at the junction (a 3-D recirculation, not a reversed section-mean discharge).
- Meade, Rayol, Da Conceicao and Natividade (1991), Environmental Geology and Water Sciences 18(2),
  105-114, doi:10.1007/BF01704664: backwater from the Amazon main stem in the lower 800 km of the
  Madeira and Purus. SEARCH SUMMARY ONLY (USGS page refused, 403); not read.
- Yangtze backflow into Poyang Lake (Hukou): whole-outlet reversal for days, July to October, when the
  lake's inflow is small against the Yangtze's. SEARCH SUMMARY ONLY (Hydrology Research 2023 and an
  EGUsphere 2025 preprint listed); not read.
- Proust, Bousmar, Riviere, Paquier and Zech (2009), Water Resources Research 45(12), "Nonuniform
  flow in compound channel: A 1-D method for assessing water level and discharge distribution":
  the Independent Subsections Method solves a momentum equation per subsection with explicit lateral
  exchange of mass AND momentum, and does not impose the downstream discharge distribution. ABSTRACT
  READ (AGRIS record); the full text (HAL) refused.
- Bousmar and Zech (1999), the Exchange Discharge Model: momentum transfer proportional to the velocity
  gradient at the interface times the exchanged discharge. SEARCH SUMMARY ONLY.
What the sources show (as read): reversal into a tributary or a floodplain lake is real when the main
stem's stage rises against a small tributary (Rowland, Yan's citations; Poyang and the Amazon by search
summary), as a reversal of the WHOLE mouth's flow, transient with the stage; at a confluence, reverse
flow appears as a 3-D separation zone. None read describes a steady state in which the channel at a
section flows upstream while the floodplain at the same section carries more than the whole discharge
downstream into a water surface higher than its own energy.

## 7. Interpretation (HYPOTHESIS, from sections 1-5)

The reversed states are valid roots of the rows as written (residuals 1e-14) but not of the physics:
1. The floodplain of the last node above a water level (an outlet with a level, or a tributary's last
   node under junction "level") has no row tying it to that level: the floodplain rows relax
   downstream (each reach's row sits at the node below; the head's split closes the top), the channel's
   row alone ends on the level. Under junction "energy" the creek's floodplain row across 9-10 is in
   the trunk's row only as 0.0596 of a discharge-weighted sum, so it can be off by 9.6 cm.
2. Under strong backwater the last reach's water surface is nearly flat, and the floodplain at that
   node has a conveyance ten times the channel's (K_f 4127 against K_c 396): a 1 mm drop over 100 m
   carries 11.6 m3/s, twice the creek's discharge. sigma there is set by a near-zero difference, so
   several roots sit close (three at the level junction, h differing by 2 to 9 cm).
3. Nothing in the rows asks Q_c >= 0 (S_c = Q_c |Q_c| / K_c^2 is written for either sign) and the
   transfer between the parts is free of energy, so the channel can take Q - Q_f < 0 and close the
   loop by flowing back from the level, its energy rising downstream over the last reach.
The roots' water surface at the last node lies below the level it drains to (by 2 cm level, 9 cm
energy, 17 cm creek alone) and the floodplain's 11.6 m3/s would have to climb into it: the floodplain
part of these states is not physical. The physical root (by continuation) has phi near the conveyance
split (0.83-0.92) and the water surface on the level.
Implication if it were taken as real: the dissipative exchange would carry Q_c + |Q_c| from the
channel to the floodplain over the last reach (Q_f9 - Q_f8 = 11.591 - 3.781 = 7.81 m3/s at +1.0 m, level), and the channel's sediment
transport would run upstream at the creek's mouth; both are products of the missing floodplain
boundary condition, not of the river.

## 8. Proposals (one sentence each, costed; nothing built)

A. At the last node above a water level (outlet and level junction), close the floodplain by the
   divided split (S_f = S_c, as at heads) in place of the row of the reach above, so that the split
   there is the conveyance split (0.915 at the Y's node 9, against the good root's 0.833 under the
   split weight: it would move that root too); cost: one row per such node in
   `_energy_rows_two` (and its scaled and floor forms) with its Jacobian, the level-junction tests that
   compare two flows to the creek alone, and every two-flow test with an overbank outlet re-measured.
B. Alternatively give that node's floodplain its own row ending on the level (as the channel's does)
   and drop the head's split condition, making the floodplain a downstream-controlled boundary problem;
   cost: changes the rows' design ("the split relaxes downstream") everywhere, larger than A, and
   needs its own analysis of the split mode.
C. Under junction "energy", give each tributary's floodplain its own row into the trunk's first node
   instead of the discharge-weighted sum, so that a 6 % tributary cannot hide a 9.6 cm violation;
   cost: one more row per junction and a matching unknown or closure at the trunk's first node.
D. A bound 0 <= phi <= 1 in the line search: measured NOT to work (section 5); listed so it is not
   tried again.
E. In evolve and flow-alone, start each solve from the last solve's state (continuation) rather than
   the divided split, as the evolve parts already do; cost: none in the rows, but it only chooses the
   basin and leaves the spurious roots (sections 3-4).
F. Long term: a lateral exchange with a momentum or energy cost (Proust et al. 2009; Bousmar and Zech
   1999) so that transfer between the parts is not free; cost: new terms and Jacobian in every two-flow
   row, overlaps the dissipative-transfer work, the largest of these.
