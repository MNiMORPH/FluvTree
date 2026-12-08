# Two flows sharing one water surface (flow_parts="two")

STATUS: COMPLETE (stage 1 built and tested; stage 2 built and tested, its four cases measured, not yet better than the divided channel there; see the end)

Branch feature/two-flow (worktree ~/models/FluvTree-two-flow), from feature/dynamic-width at d5bc8c8.
Build authorized by AW (2026-12-07, "Then move forward"); design in the brief: the split of the
discharge between channel and floodplain carried as a state, two energy rows per reach sharing one
water surface, dissipative lateral transfer, an option off by default.

## Log (newest at the end)

- 2026-12-07: started. Read the measurement (docs/analysis-subsection-criticality/), LITERATURE.md
  (F13 and Synthesis 3), the solver's flow functions.

## Stage 1: the flow alone (BUILT, commit aa87892)

### Equations as built (`_geometry_two`, `_parts_two`, `_energy_rows_two`, `_flow_once_two`)

Unknowns per node: the depth h and sigma = Q_f / K_f (signed root of the floodplain's friction slope).
Q_f = K_f sigma, Q_c = Q - Q_f, phi = Q_f / Q (reported, `floodplain_share`). Each part's energy level
above the thalweg: l_c = h + (Q_c / A_c)^2 / 2g, l_f = h + (K_f / A_f)^2 sigma^2 / 2g; friction slopes
S_c = Q_c |Q_c| / K_c^2, S_f = sigma |sigma|. K_c, K_f as `_flow` (Debord's factors where asked).
- Channel row of the reach below node j (row j): z_t + l_c (j) - (z_t + l_c)(down) - L (psi S_c(j) + (1 - psi) S_c(down)).
- Floodplain row of the reach below node j is the row of the NODE BELOW (row n + down), summed over the
  reaches arriving there by each one's share of the discharge (`_q_share`; 1 except at a junction):
  z_t + l_f (j) - (z_t + l_f)(down) - L ((1 - psi) S_f(j) + psi S_f(down)).
- Head (no water arrives from above): one friction slope, L (S_f - S_c) = 0 (the conveyance split).
- Outlet: the channel row only. Normal flow: S_c L = z_t - z_t,bl. A water level: the lower end is the
  section at base level at the level's depth (no Froude fade), its split the divided channel's.
- No discharge: h = 0, sigma = 0.
- psi: today's weight (0.5, or the fitted weight formed from the divided section's friction slope, so
  that it is a function of h alone). As first built the floodplain row took it mirrored; since the
  depth-weight build (2026-12-07, docs/analysis-depth-weight/BUILD.md, its decision 4) a fitted weight
  always carries the split's weight (split_weight="fitted", or depth_weight="modal"), and the mirror is gone.
- Newton in eta = h / h_ref and s = sigma / sigma_ref (sigma_ref = root of `_depth_scale`'s slope,
  rounded to a power of two), damped as `_flow_once`. Jacobian exact (analytic derivatives of K_c, K_f,
  (K_f / A_f)^2 in h, Debord included; through the fitted weight as today).

### Decisions taken in the build (each a proposal for AW)

1. STATE sigma = Q_f / K_f, not phi. With phi as the Newton unknown the conveyance-form row
   Q_f |Q_f| = K_f^2 S has a double root at phi = 0 wherever the floodplain is dry (its derivative in phi,
   2 Q^2 |phi|, is zero there): the Jacobian is singular at every in-bank node. With sigma, Q_f = K_f sigma
   is the conveyance form built into the variable: Q_f -> 0 with K_f (as y^(5/3)), u_f = (K_f / A_f) sigma
   -> 0 (as y^(2/3)), the floodplain head -> 0 with a derivative going to 0 (y^(4/3)); every term is C^1
   through the bank top, with no division and no switch. Where the floodplain is dry sigma is a ghost: the
   slope the floodplain would have, set by the water surface. Q_f is formed directly, never as Q - Q_c
   (AW's round-off point). phi is what is reported and stored.
2. THE SPLIT RELAXES DOWNSTREAM, so its condition belongs at the HEADS, not the outlet. First build put
   both conditions at the outlet (each part at the bed slope): the Jacobian of F_backwater (dx 200 m)
   had a condition number of 1.2e21 and Newton failed at its first step. The linearized step from node
   to node has eigenvalues 0.32 and -1.61 (marching upstream): the water surface decays upstream, the split
   GROWS upstream (decays downstream; its relaxation length was about 24 m against reaches of 200 m, from
   the trapezoid's factor). Derivation (continuous, heads small): d(h_c - h_f)/dx = -(S_c - S_f); more
   water on the floodplain lowers both, so a departure of the split decays DOWNSTREAM. So: split at the
   heads (one friction slope), floodplain row owned by the node below, outlet one row (the channel's).
   At a junction the arriving floodplain rows are summed by discharge share (one row for the trunk's first
   node), which keeps the count at 2n. After this change F_backwater converged in 7 iterations.
3. FLOODPLAIN ROW'S FRICTION WEIGHT MIRRORED (1 - psi on the node above). REPLACED 2026-12-07 (the
   depth-weight build, decision 4): a fitted weight now always carries the split's own weight, which does
   what the mirror did with the split's length (measured there: without the mirror L_Fr0.5_high fails at
   every dx; with the split's weight it is the divided channel to 2e-12 m). As first built: with the fitted weight
   (psi -> 1 on reaches long against the backwater) the floodplain row lost its dependence on S_f(down)
   and L_Fr0.5_high (in bank, fitted) failed at the first step. Mirrored, a long reach takes the lower
   node's slope for the split, which damps a departure in one reach downstream. With the constant weight
   0.5 both rows are the trapezoid, as today.
4. CELLS WITH NO CHANNEL (bank height 0): no special treatment. With H = 0 the section is the labeled
   channel strip and the rest of the valley at one depth; both rows are regular there (no onset), and in
   normal flow the split is the conveyance split. Nothing is held. (Alternative: hold phi at the divided
   split there, which needs one combined row and a mixed reach where the node below is open; not built.)
5. NOT WRITTEN FOR (refused with a ValueError): the stability floor (solve_flow needs
   stability_floor=None), junction="level", hydraulics_form="scaled", the centered form, a floodplain with
   relief. Supercritical flow is therefore out of reach (F_break, F_jump fail without the floor, as the
   divided channel does). The Froude fade at base level is not applied (the level is taken at its depth).
6. Reported by solve_flow with "two": `floodplain_share`, `discharge_channel`, `discharge_floodplain`,
   `energy_head_channel`, `energy_head_floodplain`, `friction_slope_channel`, `friction_slope_floodplain`;
   `energy_head` and `friction_slope` are the discharge-weighted means of the parts' (energy flux, and its
   loss); Froude numbers from the state's split.

### Default unchanged
Suite 682 passed with the code in (152 s). A default run (solve_flow on F_banks_fall and L_Fr0.95_high
at dx 50 m with the default floor and fit, and 3 one-year evolve steps of the Beaver Y) hashes the same
at d5bc8c8 and at aa87892: 86393e1df607fecc1d62e2e88fa10381e3888a6aa24474467908f2fd34f0a917.

### Tests (tests/test_two_flow.py, 23 cases, 1.6 s) and bites (bite.py, bite.out)
- (a) in bank (U_Fr0.5, L_Fr0.5_high, L_Fr0.5_low; fit none and 10/3): share exactly 0, depths of the
  divided channel to 1e-10 m (measured 1.0e-12 and 3.0e-14 m on L_Fr0.5_high). BITES: a 1 mm wet film
  on every floodplain, 6 of 6 fail.
- (b) F_uniform_mild, plain and rough+Debord: share = K_f / (K_c + K_f) to 1e-12, equal friction slopes,
  depths of the divided channel to 1e-10 m. BITES: the head split at a quarter of the channel's slope,
  2 of 2 fail.
- (c) Beaver bank-top node, y = 2, 5, 10, 20 mm: each part's level rises with depth at its discharge held,
  equal to 1 - Fr_part^2 to 1e-6; the divided dE/dh at 1 cm is negative. BITES: each part's head replaced
  by the energy-flux-weighted head of both, 4 of 4 fail. Table (bank_top_parts.out): at y = 0.01 m
  dlc/dh 0.8299, dlf/dh 0.9517, divided -0.1215.
- (c') Beaver Y solves (normal, and base level raised 0.3 m): node 9 over its banks by 0 to 5 cm, share
  in (0, 0.5), both parts subcritical. Does NOT bite on an instantaneous split (d2): the Y converges
  either way; it is a check that the junction solves, not of the mechanism.
- (d) falling banks, in-bank Fr 0.7, valley 1000 m, dx 10 m: the divided solve without the floor raises,
  the two-flow solve converges, and beyond 1 km of the onset the two equal the divided channel (with the
  floor) to 1e-9 m. BITES: (d1) option off inside the solve, fails; (d2) the split not a state (equal
  friction slopes at every node, each part's own head kept), fails: carrying the split is what converges.
- (e) Jacobian against central differences (F_banks_fall plain, F_backwater rough+Debord,
  F_uniform_steeper Debord; fit none and 10/3; the Beaver Y with its junction): within 1e-6 of max |J|.
  BITES: the floodplain head's depth derivative left out, 7 of 7 fail. (A first version of the junction
  case failed at 3e-4: its perturbed state put node 0 exactly on the bank top, where the channel's wetted
  perimeter has a kink that central differences straddle; the state was moved off it.)

### Measurements
Falling banks (falling_banks.py, .out; width mode "fixed"; fit none). Of 18 variants (in-bank Fr 0.3,
0.5, 0.7; valley 300, 1000, 3000 m; dx 10, 100 m) the divided channel without the floor fails on 3, all at
dx 10 m: Fr 0.5 valley 3000; Fr 0.7 valley 1000 and 3000. Two-flow converges on all 18. The suite's own
F_banks_fall (Fr 0.3, valley 300) does not need the floor (converges at dx 10, 20, 50, 100 m).
Depth difference two - divided (floor 0.1), dx 10 m, by distance from the onset (pasted):
- Fr 0.7, valley 1000 m: 0 to 100 m below the onset 4.36e-02 m; 100 to 300 m 1.32e-03; 300 to 1000 m
  2.76e-03; beyond 1 km 5e-14 m; upstream: 100 m 1.09e-03, 100 to 300 m 2.7e-06. The divided channel's
  floor acted on 864 nodes (the whole reach over the banks).
- Fr 0.7, valley 3000 m: 1.21e-01 m within 100 m below the onset, 8.51e-02 within 100 m above.
- Fr 0.3, valley 300 m (no floor acting): about 2 mm over 3 km on either side (in-bank backwater
  carries it upstream); 6e-15 m beyond 3 km.
Two-flow is higher than the divided channel at every band listed.
Beaver Y (beaver_y.py, .out; width mode "dynamic", held by solve_flow): at normal flow at base level the
two solves agree to 1.3 mm in water surface (node 8: 1.9198 against 1.9185 m; node 9 over its banks 9.0
against 9.7 mm; phi at node 9 0.049). Raising the water level at base level by 0.1, 0.3, 0.6 m: node 9
rises 5.2 and 5.3, 17.1 and 17.0, 118 and 127 mm (divided and two); node 8 FALLS 5.1 and 14.6 mm (divided) and 4.8 and 15.0 mm
(two) for 0.1 and 0.3 m, and rises 0.41 mm (divided) against 5.57 mm (two) for 0.6 m. The divided
floor did not act here (floor 0.1 and none give the same depths).
Interpretation (hypothesis, not tested): at this Y the creek is steep (S 0.00238, backwater length about
180 m against reaches of 100 m), so little of a trunk rise reaches node 8 under either method; the fall of
node 8 for small rises is in both, and in the two-flow rows it reads as a side-weir effect (more of the
creek's water onto the floodplain at node 9 lowers the channel's velocity head there more than the
water surface rises). Only at 0.6 m does the two-flow pass an order of magnitude more of the rise to
node 8. So the Beaver Y is not a strong test of a false control blocking the backwater; the falling-banks
variants are where the divided channel fails.

## Stage 2: the coupled bed-flow system (BUILT, commit 005db26; measurements below)

### As built
- sigma is a fourth unknown of `_newton`: (z_t, z_f, eta, s = sigma / sigma_ref), columns scaled as in
  stage 1. The rows: the two bed-material balances as today, then the channel's energy rows and the
  floodplain's (`_rows_two_system`, the same rows as stage 1 with the constant friction weight; outlet:
  normal flow, or the channel's energy level at base level, its derivatives in the outlet node's bank
  height and width by forward differences as `below_outlet` does today).
- `_section` at the nodes' own sections reads sigma of the trial state (`_sig_now`) and takes each part's
  boundary stress from its own discharge: S_c = (Q_c / (A_c K R_c^(2/3)))^2, S_p from u_f = (K_f / A_f)
  sigma (with Debord's factors, the slope of rho C_f u^2 as today; without Debord the parts' friction
  slopes). So transport, the exchange (through the channel's load), and the width law see the split.
  PROPOSAL: a trial state can carry water upstream in a part (Q_c < 0 or sigma < 0); the laws are then
  given a slope of zero (np.maximum(S, 0)), never a negative one. A converged state has had none.
- Partials in sigma: forward differences of 1e-7 of |sigma| (at least 1e-13), the width re-solved, as for
  h and H today; the face rule "law" carries them (`names` now h, H and sigma).
- sigma is accepted with the state at the end of each part (`_sig`), restored after a failed part, and
  kept between steps; a flow-only solve after a channel is cut or erased (`_settle_flow`) solves it too.
- Written for no fitted friction weight, the face rule "law" and junction="energy" (evolve's defaults);
  refused otherwise.

### Checks
- Default run unchanged: suite 705 passed; the default-run hash equals d5bc8c8's (86393e1d...).
  (A first version broke 4 suite tests: my matrix size `m` was overwritten by a mask named `m` in the
  centered branch of `_system`, and `_supercritical` was called with an argument a test's stand-in
  does not take. Both fixed before the commit.)
- Coupled Jacobian (4n x 4n) against central differences of the residual with the width re-solved,
  Beaver Y, normal flow and a level 0.3 m up: within 7.0e-7 of its largest entry (test
  test_coupled_jacobian_against_differences; BITES: the sections' sigma columns left out, 2 of 2 fail).
- In bank, evolve (sand reach of the Beaver creek, width mode "dynamic", 2 steps of 1 yr): two-flow
  equals the divided channel to 1e-9 m (measured 5.7e-13 m on 3 steps) (test
  test_evolve_in_bank_is_the_divided_channel; BITES: a 1 mm film on every floodplain, fails).

### Measurements (stage 2; scripts and outputs in this folder)
- FIFTH STEP AFTER THE CUT (step5.py, f = 1e-3; step5_f1e-3.out; gravel, width mode "dynamic"). Both
  fail the fifth step with StepStalledError (100 parts): divided after 0.079 of the step (90 failed
  solves), two-flow after 0.020 of it (186 failed solves). Steps 1 to 4: parts 20, 2,
  2, 1 (divided) against 31, 4, 2, 2 (two); wall 18.2 s against 86.9 s for the first. The cause is not
  the bank-top reading (step5_state.py, .out): before the fifth step one cell is supercritical by each
  part's own Froude number, node 19 (segment 0's last node, above the junction), a cell with NO channel,
  sheet flow 0.152 m deep over 495 m, Fr_c 1.082 and Fr_f 1.071. Real supercritical flow, which neither
  method solves without the floor; two flows do not cure this case.
- ELBA Y (whitewater_y.py elba 10; .out; width mode "dynamic"): the two runs agree to the printed
  millimeter for 7 yr (1 part per step, then 2). Then a channel at the head of the smaller tributary fills
  in both (H min 0.024, 0.005 m at 8 and 9 yr) and they part: at 10 yr 31 parts (44.5 s) against 52
  parts (327.4 s, one channel erased); thalwegs differ by up to 1.045 m at node 0, widths by 6.2 m.
- COBBLE AGGRADING (cobble.py; .out; width mode "dynamic"): both fail the first 1-yr step, divided with
  StepStalledError (0.77 of the step), two-flow with "does not converge ... supercritical in 6 cells".
  At S 0.04 the cobble flow is supercritical; no floor in either run. (The state differences printed at
  the end of cobble.out are between two failed states and mean nothing.)
- BEAVER Y (whitewater_y.py beaver 10; .out; width mode "dynamic"). Divided: 10 yr in 59.6 s; parts
  28, 2, 2, 1, 7, 5, 10, 2, 1, 1; 3 channels born, 4 erased; at 10 yr the larger tributary's thalweg up
  to 1.7 m higher than at the start (node 0: 2.572 m against 0.83 m), banks 0.017 to 0.056 m, Beaver
  Creek's channels filled (H 0 to 0.003 m), trunk banks 0.10 to 0.34 m. Two flows: steps 1 to 5 go
  (parts 6, 8, 3, 3, 5; no channel born or erased; banks of the larger tributary and the trunk 1.19 and
  1.08 to 1.11 m at the end), and step 6 STALLS (StepStalledError: 100 parts, 0.567 of the step, part
  5.6e-5 yr, 113 failed solves; 1024.7 s in all). At the stall the thalwegs differ from the divided
  run's at 10 yr by up to 1.81 m (node 0), widths by 16 m (node 6).
  Interpretation (hypothesis, not tested): under the divided channel the large tributary and the trunk
  fill within the 10 yr, under two flows they keep their banks through 5 yr; the difference is in the
  boundary stresses near bankfull (the split carried as a state rather than recomputed from the
  depth), and the Beaver creek's channels fill under both. Why the two-flow step 6 stalls is not found.

### Where stage 2 stands
Built, tested where the mechanism acts (Jacobian, in-bank identity), default unchanged. On the four
cases asked for it does NOT yet run more cleanly than the divided channel: the fifth step and the cobble
case fail under both (real supercritical flow, no floor in either); Elba matches for 7 yr then needs more
parts; Beaver runs 5 yr with fewer parts and no channel events, then stalls in step 6. Cost: the sigma
partials re-solve the width once more per Newton iteration; steps that need many parts cost 2 to 7
times the divided channel's (Elba 10 yr: 327 against 44.5 s; fifth-step case, first step: 86.9
against 18.2 s).

## Proposals and open items (for AW)
1. State sigma = Q_f / K_f in place of phi (decision 1 above); phi is reported.
2. Split condition at the heads and the floodplain row owned by the node below (decision 2): the split is
   a downstream-relaxing state, measured; a split at the outlet is ill posed (condition 1.2e21).
3. The floodplain row's friction weight mirrored (decision 3); replaced by the split's own weight, fitted to
   its relaxation length, whenever a fitted weight is on (docs/analysis-split-weight/,
   docs/analysis-depth-weight/BUILD.md).
4. Cells with no channel solved as two parts at one depth, nothing held (decision 4).
5. No exchange term (AW's choice); the EDM turbulent exchange stays a later option.
6. Supercritical flow: two flows have no floor. The fifth step and the cobble case need one (a per-part
   floor, or the existing floor written per part) before two flows can be judged there.
7. Not found: the cause of the Beaver step-6 stall under two flows. Next look: which rows carry the
   residual in the failed parts (a copy of `_newton` with prints, as step5_diag.py does).
8. The base level's Froude fade is not applied under two flows (the level at its depth); the fitted
   friction weight is not written for evolve with two flows.
