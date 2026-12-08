# The lateral exchange's cost on a floodplain with relief (flow_parts="two")

STATUS: COMPLETE (built private, off by default; measured; suite 1109 passed)

Branch feature/exchange-with-relief (worktree ~/models/FluvTree-exchange-relief), from
feature/dynamic-width at 01bd858. Asked (AW, 2026-12-08): "Die Ueberflutung von Auen erfolgt zuerst in
Senken. Dafuer kommt tatsaechlich nicht diese duenne Folie, sondern sie sind dicker und dafuer mit
weniger [Ausdehnung]." Then: "Ich glaube, wir koennen dafuer diese Aue parametrisieren." Then:
"Perhaps this can be your tapering of flow resistance with shallower flows."

## Log (newest at the end)

- 2026-12-08: started. Read docs/analysis-exchange-cost/NOTES.md, analysis-floodplain-relief/NOTES.md;
  `_exchange_two`, `_geometry_two`, `_flow`, the scaled shape ratios.
- Checked: J(a) = (3/8) a 1F1(1; 11/3; -a) (scipy.special.hyp1f1) against scipy quad of its integral,
  a from 1e-8 to 3e3 (120 values): largest relative difference 1.8e-15.
- Built: 2dfe609 the floodplain's shape (`_floodplain_shape`, "even" default or "exponential"), e353fec
  the exchange's route on the wetted bands with the depressions' position (`_depression_position`).
  Hashes A, B, C (defaults) and R (even spread) equal to 01bd858 after each (hash_before.out,
  hash_shape.out, hash_route.out). Relief 0 reproduces the exchange-cost harness exactly
  (measure_r0_even.out: old 240 / 218 / 47 / 30 / 171; new 278 / 96 / 11 / 4 / 85).
- Ran run_all.sh: reliefs 0.05, 0.1, 0.2 m; even and exponential; p 0, 0.5, 1 (outputs
  measure_r<relief>_<shape>_p<p>.out; a restart skips finished files). Done; tables below.
- Issue #2 (issue2_relief.py), the fixed-channel suite (fixed_relief.py), a remaining stall (diag_fail.py),
  tests and bites (bite.py), full suite: done.

## 1. The floodplain's parameters (each a PROPOSAL; all private for now)

AW: "Ich glaube, wir koennen dafuer diese Aue parametrisieren." Three numbers, each with a meaning:

1. `floodplain_relief` s [m] (public, exists): the scale of the distribution of the floodplain's ground
   elevations, whose mean is the bank top (so H stays the mean floodplain height above the bed). Even
   spread: the half-range; exponential: the mean height of the ground above its lowest point. Default 0
   (flat), as now.
2. `_floodplain_shape`, the CDF of the ground elevations: "even" (default; the uniform CDF, as built on
   2026-12-07: the wetted share F rises linearly from H - s and reaches 1 at H + s) or "exponential"
   (the CDF of the bedrock floor's cover factor 1 - exp(-h/H) in the diffusion solver,
   docs/HANDOFF-valley-network-floor-backwater.md 3.2: the maximum-entropy distribution of a positive
   height of known mean; F = 1 - exp(-x_s/s), x_s the water over the lowest ground, s below the bank
   top; F never reaches 1, so the floodplain is never all wet). These are the two cases named in that
   handoff: the even spread is the uniform CDF, the taper the exponential one. Exponential, derived and
   built: mean depth over the whole width y = s (a - F), a = x_s / s; mean of the depths to the 5/3
   m = x_s^(5/3) J(a), J(a) = (3/8) a 1F1(1; 11/3; -a) (Kummer's form; scipy.special.hyp1f1, within
   1.8e-15 of quadrature, a 1e-8 to 3e3); dm/dx_s = (x_s^(5/3) - m) / s (Leibniz, exact); conveyance
   K_f = K_fp W m, so K_f rises as x_s^(8/3) from the lowest ground and smoothly towards K_fp W x^(5/3)
   (AW's "tapering of flow resistance with shallower flows": no film onset at the bank top). Area,
   hydraulic radius, g2, Debord, the scaled ratios: through `_bands`, the same code paths as the even
   spread. Sediment load: Gauss points over the wet bands in six pieces (cuts at 0.5, 1, 2, 4, 8 s):
   within 7.8e-6 of adaptive quadrature with the tapered Wong-Parker law at 300 depths (two pieces:
   3.3e-4; the law's own threshold corner is what limits it). Not written: `channel_blend` (refused).
   A shape parameter beyond these two: not needed for the onset question (both shapes give the same
   answers on the harness, section 3); if wanted, a gamma family of shape k (k = 1 exponential; large k
   toward a single elevation) would interpolate; not built, as it touches every relief path.
3. `_depression_position` p in [0, 1]: where the wetted bands lie across each half-width. The crossing
   water's route reaches over l = W F / 2 + p (W - W F) / 2 of each half-width with the wetted bands
   spread evenly along it (their share of each lateral line F_r = W F / (2 l)). p = 0: the wetted bands
   beside the channel (route W F / 2, the water travels only over wet ground); p = 1: scattered over
   the whole half-width (route W / 2 through wetted share F; the mean distance of the wetted ground
   from the bank is then W / 4, the half-width's centroid). One number from 0 (beside the channel) to 1
   (scattered to the valley wall). Depressions held only against the valley wall, behind dry ground
   (AW's "1 at the valley wall" in the coordinator's wording), are NOT represented: the crossing water
   cannot cross dry ground without a connecting channel, which would be a fourth parameter (its width);
   not built. Default 0: PROPOSAL, because it is the softest route and the measurements below give it
   the most converged solves at reliefs 0.05 and 0.1 m; natural levees put the depressions (backswamps)
   away from the channel, which argues for p > 0: AW's call.

## 2. The exchange's route with relief (as built, e353fec)

Over each reach, with F and d (the wetted share and the mean depth over the wetted bands, `_bands`) at
each end: wetted width W_w = mean of W F at the two ends, depth d_b = mean of d, F_b = W_w / mean W,
F_r = F_b / (F_b + p (1 - F_b)); lateral velocity at the bank v_0 = |dQ| / (2 L F_r d_b); the
floodplain's added friction power P_f = K_fp^-2 d_b^(-1/3) W_w [(u_f^2 + v_0^2 / 3)^(3/2) - |u_f|^3],
u_f = Q_f / A_f (the wetted mean). Channel part unchanged; charged to the parts as before. The head term
is unchanged but its area derivative is now the wetted share F (was 1 where wet, wrong with relief).
Relief 0 takes the old code (hashes equal). Jacobian by forward differentiation (`_Fwd`): against
central differences within 7e-8 of a largest entry 2.5e2 (F_backwater, every node partly wet, relief
0.5 even and 0.2 exponential, p 0, 0.5, 1, plain and scaled) and the terms' own derivatives within 3e-8
of their largest (scratch check; the tests hold 1e-6).

## 3. Measurements (numbers pasted from the .out files)

### 3a. The 278-solve harness (measure_relief.py; table.out; mode_table_new.out, nonconstant.out)
Relief is set after the solver is built, so every relief solves the same channel, bed and level.
"old" = cost off, "new" = cost on (both terms); criteria of docs/analysis-exchange-cost/summary.py.

| relief, shape, p | rows | solves | converged | phi > 1 | ws < level | clean |
|---|---|---|---|---|---|---|
| 0 | old | 240 | 218 | 47 | 30 | 171 |
| 0 | new | 278 | 96 | 11 | 4 | 85 |
| 0.05 even | old | 240 | 208 | 34 | 28 | 174 |
| 0.05 even p 0 | new | 276 | 177 | 19 | 11 | 158 |
| 0.05 even p 0.5 | new | 276 | 152 | 19 | 10 | 133 |
| 0.05 even p 1 | new | 276 | 127 | 12 | 4 | 115 |
| 0.1 even | old | 240 | 205 | 33 | 23 | 172 |
| 0.1 even p 0 | new | 277 | 250 | 20 | 12 | 230 |
| 0.1 even p 0.5 | new | 277 | 196 | 16 | 8 | 180 |
| 0.1 even p 1 | new | 277 | 182 | 16 | 4 | 166 |
| 0.2 even | old | 240 | 221 | 43 | 23 | 178 |
| 0.2 even p 0 | new | 279 | 257 | 56 | 19 | 201 |
| 0.2 even p 0.5 | new | 279 | 260 | 55 | 20 | 205 |
| 0.2 even p 1 | new | 279 | 257 | 25 | 7 | 232 |
| 0.05 exp | old | 240 | 205 | 31 | 23 | 174 |
| 0.05 exp p 0 | new | 273 | 187 | 22 | 11 | 165 |
| 0.05 exp p 0.5 | new | 273 | 145 | 13 | 3 | 132 |
| 0.05 exp p 1 | new | 273 | 132 | 19 | 9 | 113 |
| 0.1 exp | old | 240 | 207 | 35 | 27 | 172 |
| 0.1 exp p 0 | new | 277 | 243 | 48 | 16 | 195 |
| 0.1 exp p 0.5 | new | 277 | 195 | 16 | 12 | 179 |
| 0.1 exp p 1 | new | 277 | 172 | 19 | 7 | 153 |
| 0.2 exp | old | 240 | 222 | 46 | 20 | 176 |
| 0.2 exp p 0 | new | 279 | 263 | 49 | 15 | 214 |
| 0.2 exp p 0.5 | new | 279 | 259 | 52 | 19 | 207 |
| 0.2 exp p 1 | new | 279 | 251 | 47 | 17 | 204 |

By weight (mode_table_new.out): the roots with phi > 1 sit in the constant weight (fit None, split
None): e.g. relief 0.2 even p 0, 53 of its 67 converged; the three other weights together
(nonconstant.out; solves / converged / phi > 1 / ws < level / clean): relief 0, 210 / 82 / 2 / 2 / 80;
0.1 even p 0, 210 / 190 / 2 / 0 / 188; 0.2 even p 0, 210 / 190 / 3 / 2 / 187; 0.2 exp p 0,
209 / 193 / 0 / 0 / 193; cost off at relief 0, 180 / 166 / 7 / 6 / 159.
Failures by start (cost on): relief 0, 182 failed solves over all starts; relief 0.1 even p 0, 27, of
which 16 from sigma*3 (three times the divided split, a far start) and 4 from the solver's start; 0.2
exp p 0, 16, 12 from sigma*3, 1 from the solver's.
One remaining stall diagnosed (diag_fail.py; creek alone +0.75 m, fit 10/3, solver's start, relief 0.1
even p 0): max|G| stalls at 1.168e-3 in the outlet's channel row, node 4 0.746 m over the bank top
(F = 1), phi4 1.696: a reversing channel at the outlet, not a film onset.
INTERPRETATION (hypothesis): relief cures the film-onset stalls without continuation: with the fitted
and split weights, 82 of 210 converge at relief 0 and 187 to 193 of 209 to 210 at relief 0.1 to 0.2 m,
nearly all clean; the 0.05 m relief helps less (153 to 157 at p 0). What remains is the constant weight's
circulation (phi > 1 at every relief, cost on or off), which the cost with relief does not remove
(the route over wetted bands is softer than the film's, so it pays less for the circulation). The
position matters at 0.05 and 0.1 m (p 0 converges most) and little at 0.2 m.

### 3b. Issue #2 (issue2_relief.py, .out; light Y +0.5 m, modal, fit 10/3, energy junction)
Relief 0: cost off, two solutions (node 8 +1.0455e-02 m from the solver's start, -5.0615e-03 m from
the divided channel's); cost on, the overbank one (+1.2972e-02) and three starts FAIL. With relief, at
every relief 0.05, 0.1, 0.2 m, both shapes, cost off: ONE solution from all four starts (solver,
divided, h*1.05, h*0.95), e.g. even 0.05 m node 8 -7.0756e-03 m over the bank top (F8 0.4292), even
0.2 m -7.2776e-02 (F8 0.3181), exponential 0.1 m -3.6310e-02 (F8 0.4711). Cost on: every converged
start lands on the same solution; starts fail at relief 0.05 m (even p 1: three of four; exponential p 0:
one; p 1: two) and at even 0.1 m p 1 (one); none fail at 0.2 m.
INTERPRETATION (hypothesis): issue #2's two solutions are the flat floodplain's onset corner (relief's
"bank-top false control"); relief alone removes the duplicity. Not proven (four starts, no continuation).

### 3c. The fixed-channel suite (fixed_relief.py, .out; dx 200 m; no floor, the floor per part being
refused with relief); reliefs 0.1 even p 0 and 1, 0.2 even p 0, 0.1 exp p 0 and 1, 0.2 exp p 0
- In bank (U_ and L_ cases): on minus off exactly 0; on minus the divided channel at most 2.349e-12 m.
  L_Fr1.3_drowned fails under two flows off and on (divided converges), in every configuration.
- Uniform over the banks (F_uniform_mild, F_uniform_steeper): on minus off at most 2.887e-15 m.
- Non-uniform overbank: max |h_on - h_off| 2.7e-05 (F_backwater rough) to 6.0e-03 m (F_break rough
  Debord, 0.1 even p 1); at the node of largest share the stage moves by at most 0.4 mm except F_break
  (up to 6 mm) and F_jump.
- F_jump: phi up to 4.946 (on) and 3.186 (off), spurious both, as without relief (5.298 / 3.248).

## 4. Tests, bites, defaults
tests/test_exchange_relief.py, 29 cases, about 6 s: the exponential bands' y, F, m, d and load against a
direct mean over 200,000 bands (5e-5; F and d 1e-3, a count of wet bands; load 2e-5) and their
derivatives against differences; exponential plain equals scaled with the cost (1e-10 m); the Jacobian
with relief against differences and the exchange terms' derivatives against differences (1e-6), every
node partly wet, both shapes, p 0 and 1, plain and scaled; the same at the Beaver Y junction near the
onset; the route identity sum Q_p T_p = L P with P formed from the wetted bands (1e-8), both shapes, p 0,
0.5, 1; p acts only where the bands are partly wet (identical at relief 0.2 m with every node over its
highest band, 1 % or more apart at 0.5 m); in bank with relief equals the divided channel (1e-10 m);
uniform flow over the banks unchanged (1e-12 m); refusals; defaults.
Bites (bite.py, bite.out, each on a scratch copy): the route over the flat film 7 fail; the position
ignored 5; the head term's area derivative of a flat floodplain 8; the wetted depth's derivative 12; J's
factor 3/8 as 3/7 7; the load over one piece 1; the position's refusal removed 1. Control 29 pass.
Defaults: hashes A, B, C (defaults) and R (even spread, divided and two flows, plain and scaled, evolve)
equal to 01bd858 (hash_before.out against hash_shape.out, hash_route.out, hash_after.out). Full suite:
1109 passed, 0 failed (1080 before plus the 29 new). The old test refusing relief with the cost now
refuses a position off [0, 1] instead.

## 5. Proposals and open items for AW
1. Relief with the cost: the onset stalls go (3a); PROPOSAL: use the cost only with relief (0.1 m or
   more on the light Y), and with a fitted or split weight. The constant weight keeps its circulation.
2. The three floodplain numbers (section 1) and their defaults (even, p 0) are proposals; p's value and
   whether depressions behind dry ground (a connector) are wanted are AW's.
3. The exponential shape is built for flow and load; not for `channel_blend`, nor the floor per part
   (refused with any relief, as before). The shape and position are class attributes: the start
   (`_read_initial_channel`) sees the shape only when set on the class before construction.
4. Not chased: F_jump's spurious two-flow roots; L_Fr1.3_drowned failing under two flows; F_break's
   two-flow minus divided difference (up to 0.153 m at 0.1 m relief); proof of issue #2's uniqueness.
