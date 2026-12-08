# A dissipative lateral exchange in two flows (flow_parts="two")

STATUS: COMPLETE (built behind a switch, off; measured; suite 1080 passed)

Branch feature/exchange-cost (worktree ~/models/FluvTree-exchange-cost), from feature/dynamic-width at
493d785. Asked (AW, 2026-12-08): "Try your idea. Also consider the full drag along the integrated
route: not an ideal energy surface. Lateral motion always costs energy without gaining any." And:
"Maybe there is a more generalizable way to do this so we don't need special cases."

## Log (newest at the end)

- 2026-12-08: started. Read docs/analysis-two-flow, analysis-creek-backflow,
  analysis-floodplain-row-at-level; the two-flow rows in src/fluvtree/solvers/evolving_channel.py.
- 2026-12-08: built (commit c07c16c), switch off by default; default hashes A, B, C (default_hash.py,
  the option-B notes' script) equal at 493d785 and here: hash_before.out, hash_after.out.

## 1. The formulation as built (each choice a proposal for AW)

Switch `exchange_cost` (class attribute): None (default, the rows as they were) or "dissipative".
`_exchange_terms` (a check): ("head", "route") by default; either alone for measurement.
Over each reach whose two ends are states, dQ = w Q_f(below) - Q_f(above) crosses into the floodplain
(w the reach's share of the discharge below; 1 off junctions). Each part's row gains a head T_p on the
side of its friction (row: ... - L (friction) - T_p):
1. "head", the receiving part pays the deficit, no regain: the part r that receives (floodplain where dQ
   > 0, channel where dQ < 0) raises the water it takes from the other part's velocity head to its own,
   T_r = |dQ| max(u_r^2 - u_s^2, 0) / (2 g u_r A_r), u the reach means (signed) of each part's
   velocity, A_r the receiving part's mean area; an excess is lost, as the rows already lose it. So the
   loss of energy flux by the crossing water is |dQ| |H_c - H_f| >= 0 in every direction. Continuous
   (as u_r -> 0 the numerator vanishes first); kinks at dQ = 0 and u_r^2 = u_s^2.
   Against the literature (LITERATURE.md): the EDM and the ISM carry the inflow's momentum,
   q (u_L - U) / (g A) (Bousmar 2002, eq. 4.6-4.7, full text; Kaddi, Proust et al. 2024, full text),
   which for the receiving channel is this deficit plus a Borda term (u_r - u_s)^2 / 2g, and for the
   receiving floodplain a GAIN; "no regain" (AW) drops that gain. Mine charges the deficit only: the
   least that forbids creating energy. PROPOSAL; the momentum form is a one-line change if preferred.
2. "route", AW's drag along the integrated route: the crossing water's lateral discharge |dQ| / L is
   spread evenly over each part's width (each part carries its discharge evenly over its width, so it
   gains or loses water evenly), so it falls linearly from the bank to the valley wall over the
   floodplain (half its width each side: PROPOSAL, channel in the middle) and to the channel's center
   over the channel, at lateral velocity v = discharge / depth. Its added bed-friction power per unit
   length and weight, P = sum_p K_p^-2 d_p^(-1/3) w_p [(u_p^2 + v_0,p^2/3)^(3/2) - |u_p|^3],
   v_0,p = |dQ| / (2 L d_p) (the mean over the width of |V|^3 - |u|^3, V = (u, v), exact to second
   order in v/u, 23 % low when u = 0: PROPOSAL), K the parts' own resistance coefficients without
   Debord's factors (PROPOSAL). Charged to the parts in proportion to their discharges, each losing in
   its own flow direction: T_p = L P Q_p / (Q_c^2 + Q_f^2) (sum Q_p T_p = L P; never divides by a
   part's own discharge, which can pass through zero: PROPOSAL). No free parameter.
Reaches that end on a level (the outlet's, the level junction's last) carry no term: their lower end is
not a state. Jacobian exact by forward differentiation (`_Fwd`, four derivative rows per reach).
Refused: a floodplain with relief (its route is taken flat), evolve's coupled system.

## 2. The general form: which special cases it removes (answer: none of the structural ones)

The term is general (every reach, mouths not special). It does not change the system's order or its
characteristic directions: two rows, two unknowns per node, the split mode still decaying DOWNSTREAM
(docs/analysis-two-flow decision 2). So:
- the heads' split condition L(S_f - S_c) = 0 stays (uniform flow has dQ = 0, so equal friction slopes
  is still its equilibrium); the ISM does the same, "it is necessary to inject an inflow hydrograph in
  each of the sub-sections" upstream, a single level downstream (Kaddi et al. 2024, full text read);
- the floodplain row owned by the node below, and its share-weighted sum at a junction (the
  floodplain's energy-flux balance there), stay for the same reason;
- the outlet's and the level junction's channel-only rows stay: the level section has no state
  (option B measured, failing where its split passes zero);
- the friction weights (mirror gone already; split, modal) are discretization, untouched.
A form that would set the split locally needs an exchange LAW (dQ/dx from a lateral water-surface
difference across the route, i.e. two water surfaces and a third unknown per node); not built, a
proposal: it raises the order rather than lowering the special cases.

## 3. Measurements

### 3a. The creek-backflow table (measure.py, summary.py; the option-B harness, same cases, modes, starts)
"clean": converged, max phi <= 1, min Q_c >= 0, no last node's water surface more than 0.1 mm below
its level. "old" is re-run here at 493d785's rows (option B's old was at 369fc2b: 240 / 220 / 48 / 31 /
172; the corrected fitted length, default since 4cd952f, moves it by a few solves).
Pasted totals (measure_summary.out, measure_head_summary.out, measure_route_summary.out):

| rows | solves | converged | max phi > 1 | ws below level | clean |
|---|---|---|---|---|---|
| old (no cost, 493d785) | 240 | 218 | 47 | 30 | 171 |
| option B (its notes, at 369fc2b) | 278 | 169 | 38 | 9 | 131 |
| head only | 278 | 254 | 51 | 34 | 203 |
| route only | 278 | 100 | 8 | 3 | 92 |
| both terms | 278 | 96 | 11 | 4 | 85 |

By case, both terms (measure_summary.out): the light Y, level junction, phi > 1 in 1 of 32 converged
solves (old 12 of 70); energy junction 0 of 21 (old 12 of 67); the creek alone 10 of 43 (old 23 of 81).
- HEAD ALONE does not remove the circulation: light Y, level, +0.75 m, fit None split None, every start:
  phi9 1.311, ws9 4.7 mm below the trunk's (old 1.298, 4.3 mm below). The circulation's velocities are
  small (the channel near rest over the reach that reverses), so its velocity-head deficit is small.
- THE ROUTE removes most of it, and costs convergence: 100 of 278 converge from the six starts.
  Diagnosis (diag_fail.py, diag_scan.py, diag_cont.py): the stall is at a film onset, a node over its
  banks by millimeters beside an in-bank node (light Y +0.5 m: y at nodes 5 to 9 +0.0001, -0.0019,
  +0.0032, -0.0247, +0.0503 m). There the floodplain's share changes by order one across one reach and
  must cross half the floodplain (W 485 m, so 242 m each side) within L = 100 m: lateral velocities
  2 to 5 times the downstream ones, and a route loss that rises with q^3 / y^(10/3) as the film thins.
  The Jacobian there is exact (1.5e-7 against differences) but the Newton step is 728 m in h9 and the
  rows grow to 1e14 at a full step; 1e-6 of it still raises max|G|. Continuation in the cost's strength
  fails at lam 0.1 on that case.
- HOMOTOPY IN THE COST'S STRENGTH (homotopy.py, .out; from the root without the cost, lam 0 to 1, the
  step halved on a failure): pasted counts by mode, cases reached lam 1 / clean of 10 cases each:
  fit None split None 5 / 3; fit None split fitted 8 / 8; fit 10/3 10 / 10; fit 10/3 modal 10 / 10.
  The two not clean are the constant weight (energy +1.00 m phi9 1.723; creek alone +0.50 m phi4
  1.643). Every root reached with a fitted or split weight is clean, the creek's last water surface on
  or above its level (to 1e-4 m), phi at the last node 0.199 to 0.924.
  Interpretation (HYPOTHESIS): with the route the clean roots exist where the direct solves fail; the
  failures are the basin (the film onsets), not the absence of a root.

### 3b. Issue #2 (issue2.py, issue2_cont.py; light Y +0.5 m, modal weight, energy junction)
Pasted: off, node 8 over its banks +1.0455e-02 m (solver's start) and -5.0615e-03 m (divided start);
head, +1.0556e-02 and -3.6564e-03 (two remain); route, +1.2815e-02 and the divided start FAILS; both,
+1.2972e-02 and FAILS. Continued in the route's strength from the in-bank root: node 8 rises to
-2.5553e-03 m at lam 0.1 and the next solve (lam 0.158) lands on the overbank branch (+1.0854e-02),
which it follows to lam 1 (+1.2815e-02). HYPOTHESIS: the in-bank branch turns over between lam 0.1 and
0.16 (a fold), so with the route issue #2 has one solution; not proven (no arc-length continuation).

### 3c. The fixed-channel suite (fixed.py, .out; dx 200 m, plain and rough + Debord, no floor)
- In bank (U_ and L_ cases, 22 solves): on minus off exactly 0; on minus the divided channel at most
  2.349e-12 m. Uniform over the banks (F_uniform_mild, F_uniform_steeper): exactly 0 change.
- Non-uniform overbank: max |h_on - h_off| 5.0e-05 m (F_backwater), 1.2e-03 (F_banks_fall plain),
  2.6e-03 (rough Debord), 9.5e-04 (F_valley_narrows), 6.6e-03 / 7.4e-03 (F_break).
- F_jump converges under two flows without the floor (off and on) with phi up to 3.248 (off) and 5.298
  (on): spurious, both; the divided channel needs the floor there. Not chased.

### 3d. Stage-discharge over the banks
In uniform flow no water crosses (dQ = 0), so the cost changes nothing: F_uniform_mild's water surface
16.6191 m on, off and divided alike. The divided channel's known over-prediction of conveyance in
uniform overbank flow is from the interface shear, which this term does not carry; only the apparent
shear (item 3 of the brief, one coefficient: psi_t 0.16 in the EDM, Bousmar 2002; 0.02 in the ISM,
Kaddi et al. 2024; LITERATURE.md) would move it. Non-uniform: the stage at the node of largest share
moves by at most 0.4 mm (F_valley_narrows 10.4130 on against 10.4127 off).

## 4. Tests, bites, defaults
tests/test_exchange_cost.py, 23 cases, 3.6 s: the Jacobian against central differences within 1e-6 of
its largest entry where each term acts (the receiving channel's deficit, the receiving floodplain's,
the route; plain and scaled; fit None and 10/3; the Beaver Y junction at normal flow and +0.5 m; the
level junction; the modal weights held; the floor per part acting on F_break); in bank the divided
channel to 1e-10 m; uniform flow over the banks unchanged to 1e-12 m; the light Y's circulation (level,
+0.75 m, constant weight, phi9 > 1.2 without the cost) is not a root with it (max|G| > 1e-3) and the
solve continued in the cost's strength ends clean (phi <= 1, Q_c > 0, the creek's water surface not
below the trunk's); off by default; refused: an unknown value, a floodplain with relief, evolve.
Bites (bite.py -> bite.out, each on a scratch copy of the tree): route derivatives left out 16 fail;
the channel's head derivatives 13; the floodplain's head derivatives 2; the cost not charged 1 (the
circulation); a route charged without crossing water 8 (in bank, uniform, Jacobian, circulation); the
relief refusal removed 1. Control 23 pass.
Defaults: hashes A, B, C equal at 493d785 and here (hash_before.out, hash_after.out). Full suite:
1080 passed, 0 failed (1057 before plus the 23 new).

## 5. Proposals and open items for AW
1. Keep `exchange_cost` off by default. What it shows: the velocity-head deficit (no regain) is not
   what pays for the mouth's circulation (head alone: phi > 1 in 51 converged solves); the route drag
   is (phi > 1 in 8 of 100, route alone). PROPOSAL: if it is to be used, solve it by homotopy in its
   strength from the solve without it (homotopy.py: every case with a fitted or split weight reached
   a clean root, 7 to 12 solves each).
2. The route as derived (even spreading over the whole floodplain width) is stiff at film onsets in a
   wide valley (W / 2L about 2.4 on the light Y): the uniform-across-width floodplain is what is wrong
   there, not the drag. A narrower active width at onset would soften it but is a new assumption (not
   built; needs AW).
3. The structural special cases stay (section 2); an exchange LAW with two water surfaces would set the
   split locally but adds an unknown per node (not built).
4. Stage-discharge in uniform flow is untouched (no crossing); the DCM's over-prediction needs the
   interface shear (one coefficient, psi_t, whose read values differ eightfold: 0.16 EDM, 0.02 ISM).
5. Not done: arc-length continuation to prove the fold in issue #2; F_jump's two-flow roots with phi up
   to 5 (with and without the cost) not chased; the cost in evolve's coupled system (refused).
