# The stability floor per part under two flows (flow_parts="two")

STATUS: COMPLETE (built, tested, measured; Beaver Y in evolve not run; see Proposals)

Branch feature/floor-per-part (worktree ~/models/FluvTree-floor-parts), from feature/dynamic-width
at dc8a5ab. AW's request (2026-12-07): "Try splitting the stability floor." The two-flow agent's
proposal: a floor per part for supercritical flow (docs/analysis-two-flow/NOTES.md, item 6).

## Log (newest at the end)

- 2026-12-07: started. Read FRAME (two-flow, subsection criticality, the floor), the two-flow
  NOTES, `_floor_table`, `_floor_drop`, `_floor_parts`, `_parts_two`, `_energy_rows_two`,
  `_rows_two_system`, `_outlet_two`, the fixed-channel suite.

## Derivation (as built; each choice a proposal for AW)

### The stability quantity of a part
A part's row of the standard step (two-flow build: channel row of the reach below node j; the
floodplain row owned by the node below) is

    l_p(j) - l_p(down) - L (w_p S_p(j) + (1 - w_p) S_p(down)) + (z_t(j) - z_t(down)) = 0 ,

w_p the row's weight on its upper node: psi for the channel, 1 - psi for the floodplain (mirrored).
Linearized with the part's discharge Q_p held at both nodes (the part's own criticality, AW's
proposal, taken), a departure of the depth is damped upstream where

    n_p = dl_p/dh + (w_p - 1/2) L s_p > 0 ,   s_p = -dS_p/dh ,

the divided channel's criterion (docs/note-stability-limit) for one part. Each part is a rectangle:
the channel b x h (its area is b h in and over the banks), the floodplain (B - b) x y, y = h - H.
With Q_p held, dl_p/dh = 1 - Q_p^2 T_p / (g A_p^3) = 1 - Fr_p^2 EXACTLY, Debord included: the
level l_p = h + (Q_p / A_p)^2 / 2g has no conveyance in it (in the two-flow build u_f = (K_f / A_f)
sigma = Q_f / A_f with Debord's factors). Debord enters only s_p, through K_p'.

Because w_p is a function of the depth alone (the fitted psi is formed from the divided section's
friction slope, as the two-flow rows form it), n_p = 1 - Q_p^2 c_p(h), c_p = T_p / (g A_p^3) -
(w_p - 1/2) 2 L K_p' / K_p^3. So the floor's offset

    D_p(h, Q_p) = integral from h upwards of max(mu - n_p, 0) dh'   (Q_p held)

has dD_p/dh = -(mu - n_p) where the floor acts (the floored n_p is mu) and, the range bounds
being roots of the integrand or the fixed bank height, dD_p/dQ_p = 2 Q_p (integral of c_p over
the depths where it acts): exact, no difference quotient. The state carries Q_p through sigma:
Q_c = Q - K_f(h) sigma, Q_f = K_f(h) sigma, so the rows' derivatives take
dD/dh|sigma = dD/dh|Q + dD/dQ dQ_p/dh and dD/dsigma = dD/dQ dQ_p/dsigma.

### Weight 1/2: closed form
At w_p = 1/2, n_p = 1 - Fr_p^2 falls below mu exactly where the part's depth is below
y* = (Q_p^2 / (g T_p^2 (1 - mu)))^(1/3): ONE range. There the floored level is the line of slope
mu through l_p(y*) = base + y* (3 - mu) / 2:

    l_p - D_p = mu (h - base - y*) + base + y* (3 - mu) / 2   (base 0 channel, H floodplain),

continuous with its first derivatives in h and Q_p at y* (`_floor_part_rect`). One range: the
anchor at the depth of the part before (`_floor_anchor_rule = "last"`) stands above the range or
inside it (then at its top), where D = 0: the anchor has no effect at w = 1/2.

### Fitted weight, channel: as the divided table
With psi fitted, c_c has a friction term that is not closed form. The ranges of n_c < mu are found
as `_floor_table` finds the divided channel's (scan of 241 depths from 0.05 to 20 times the
channel's critical depth, regula falsi in the Illinois form, the bank height an edge), D by
Gauss's 16-point rule on each range (the kinetic term exactly), anchored as `_floor_drop` anchors
(`_floor_part_fitted`). Unlike the divided table it cannot be kept between calls: Q_c moves with
the state, so it is built at every evaluation of the rows (cost below).

### The floodplain: weight 1/2 in its floor
With the fitted weight psi > 1/2 the floodplain row's mirrored weight 1 - psi < 1/2 makes its
friction term DESTABILIZING, and with Q_f held s_f = 2 Q_f^2 K_f' / K_f^3 grows without bound as
y -> 0: n_f -> minus infinity at the onset. Its D_f then does NOT vanish with K_f: at fixed sigma,
as y -> 0+, D_f -> (psi - 1/2) L sigma^2, while D_f = 0 when dry. Measured (onset_mirrored.py,
.out; W 200 m, n 0.035, sigma^2 1e-3, L 1000 m, psi 0.9): D_f = 0.2734, 0.3720, 0.3946, 0.3990,
0.3998 m at y = 1e-1 to 1e-5 m, against (psi - 1/2) L sigma^2 = 0.4 m; at w = 1/2, n_f >= 0.96 at
every y listed (Fr_f 0.20 to 0.04): D_f = 0. So the floodplain's floor takes w = 1/2,
n_f = 1 - Fr_f^2. At fixed sigma Fr_f^2 = (K_f sigma)^2 / (g W^2 y^3) ~ y^(1/3) sigma^2 -> 0: the
floor is inactive near the onset and vanishes with K_f (test).

### The floodplain row's weight under the floor: 1/2 (FOUND by measurement)
First build: the floodplain row kept its mirrored fitted weight. F_break and F_jump on 10-m cells
with the fit and the floor did not converge (fit None: converged). Newton's first step was 1e172:
the Jacobian is ill conditioned. The marching matrix of one reach (eig.py: rows j and n + j + 1,
coefficients of nodes j and j + 1) has, per node upstream, eigenvalues (pasted):
- node 500 (subcritical, x 5 km): 0.826 and 1.751 under every variant (one mode decays upstream,
  the depth; one grows, the split, which decays downstream: as the two-flow agent found);
- node 1500 (supercritical, x 15 km): no floor 4.76 and -1.15 (fit None), 12.48 and -2.50 (fit);
  floor per part, fit None: -3.54 and -0.959; floor per part, fit, floodplain mirrored: -1.536 and
  -4.910: BOTH grow upstream (1.536^1000 = 1e186 over the 1000 nodes below the break);
  floor per part, fit, floodplain row at 1/2 (as built): -2.880 and -0.956, one each way.
  (eig.py, eig.out.)
Why (derivation, linearized, uniform reach): with weight 1/2 in both rows the step is the
trapezoid (Cayley transform) of M u' = R u, u = (h, Q_f), M = [[n_c, -e_c], [n_f, e_f]] (e_p =
dl_p/dQ_p > 0), R = [[s_c, f_c], [s_f, -f_f]] (f_p = dS_p/dQ_p > 0): det R < 0 always, and
det M = n_c e_f + n_f e_c > 0 wherever both n_p > 0, which the floor makes so. Then M^-1 R has two
real eigenvalues of opposite sign and the trapezoid keeps one mode decaying each way at any reach
length. (det M > 0 is the compound criterion of the independent subsections; the per-part floor
is sufficient for it.) A row weighted 1 - psi < 1/2 is not the trapezoid: for a stiff mode its
amplification tends to -psi / (1 - psi), beyond one. So under the floor the floodplain row takes
1/2, the weight its floor is derived for (`_floor_floodplain_half`, default True; False: mirrored,
a check). Without the floor nothing changes. With it, F_break and F_jump on 10-m cells, fit,
converge (smoke runs; full table below).

## Built (code in src/fluvtree/solvers/evolving_channel.py)
- `stability_floor` with `flow_parts="two"` is no longer refused: it is the floor per part.
  `_floor_two` (settings), `_floor_part_rect` (closed form, weight 1/2), `_floor_c_channel` and
  `_floor_part_fitted` (the channel under the fitted weight), applied in `_parts_two(..., floor)` to
  lc and lf with their derivatives in h and sigma; used by `_energy_rows_two` (rows, base level),
  `_outlet_two`, `_section` (evolve). The divided floor is skipped under two flows (`_section`,
  `_boundary`). `_flow_only` anchors the two-flow solve in passes as the divided one.
  `solve_flow` returns `floored` (either part) and `floored_channel`, `floored_floodplain`.
- Refused now: a constant weight other than 1/2 with the floor per part (`_check_two`).
- The floodplain row's weight under the floor: 1/2 (`_floor_floodplain_half`, above).
- Junctions (junction="energy"): nothing special. Each node's level is floored by its own
  section and parts; the trunk's first node's floodplain row (summed by discharge share) and the
  head rows (one friction slope, no level) are as before. Base level: the channel's level of the
  base-level section is floored by the outlet node's channel floor at the level's depth and its
  split (as the divided floor lowers the level's energy by the outlet node's D). Normal flow at
  base level has no level and no floor.
- `tests/test_two_flow.py::test_options_it_is_not_written_for_are_refused`: the floor removed from
  the refused options (it is now built); the new refusal (constant weight 0.6) put in its place.

## Tests (tests/test_floor_per_part.py, 27 cases, about 20 s) and bites (bite.py, bite.out)
- identity: each part's floored level at its discharge held has n = max(n_p, mu) to 1e-5, the level
  untouched above every range (channel weight 1/2 and fitted at L = 10 m; floodplain).
- onset: at fixed sigma the floodplain's D_f is 0 when dry and for y < 1e-3 m, Lipschitz (|dD| <=
  2 |dy|) down to y = 1e-8 m, floored at 0.2 m.
- the sheet (banks 1 m, channel 100 m gravel, floodplain 200 m at n 0.012, S 0.006, Q 330 m3/s,
  10-m cells; Fr_c 0.83, Fr_f 1.41): two flows without the floor do not reach one answer from two
  starts; with it they do; the floodplain floored at every node, the channel at none, Dc = 0.
- in bank (U_Fr1.3, the S cases, L_Fr1.3_drowned; 100 m and two at 10 m; fit and none): two flows
  with the floor per part equal the divided channel with its floor to 1e-8 m.
- Jacobian of the two rows against central differences, floor acting: F_break 1000 m (both parts),
  a steep in-bank reach at 10 m with the fit (the channel's fitted floor), the sheet at 10 m with
  the fit (the floodplain's): within 1e-6 of max |J|.
- coupled system of evolve (4n, with sigma) against central differences, floor acting in the
  floodplain (sheet, 100 m) and in the channel (steep in-bank reach): within 1e-5 of max |Jn|.
  NOT shown to bite: its partials are differences of the floored sections, so a fault in the floor
  moves residual and Jacobian together; it checks the assembly.
- the fit: F_break on 10-m cells converges with the floodplain row at 1/2, not with it mirrored.
Bites (bite.out): every test fails under its fault, except (a) the uniform in-bank cases (U_Fr1.3:
normal depth is a solution under any offset of the level; the S cases bite), and (b) dD/dQ = 0 on
the in-bank Jacobian case (in bank Q_c does not move with h or sigma; dD/dh = 0 bites it).

## Default unchanged
- Default-run hash (hash_default.py, .out): divided defaults (solve_flow with the default floor and
  fit on four fixed-channel cases at 50 m; 3 evolve steps of the Beaver Y; 2 steps with floor 0.1,
  which stall the same way in both) f5f6f037...; two flows without the floor (two solve_flow cases,
  3 evolve steps of the Beaver Y) 13dbc16d...: EQUAL at dc8a5ab and on this branch.
- Full suite (`python tests/run_tests.py -j 4`, on the checkpoint b37ff99's code): "all: 735 passed,
  0 failed, 0 skipped or expected to fail, in 726 s" (708 at dc8a5ab plus the 27 new cases).
- width_modes.json: the full-suite record came back with 12 tests only (not understood; not used);
  the 27 new cases were recorded from their own file (all "fixed") and merged into the file as it was.

## Measurements

### Fixed channel (fixed_channel.py, .tsv, fixed_channel_summary.py, .out; width mode "fixed")
36 cases x 1,000, 100, 10 m; two starts (1.0 and 1.3 x), converged = both converge and agree to
1e-6 m; errors relative to the reference (HEC-RAS's method with the DIVIDED section, 2-m nodes: over
the banks it is the divided channel's answer, not a truth for two flows). Pasted:
- fit (kappa 10/3): divided with floor converged 108 of 108; two flows without floor 88 of 108 (lost:
  every case through or above critical flow on 10-m cells, and F_jump@1000); two flows with the floor
  per part 107 of 108 (lost F_jump@1000, also lost without the floor). On the 88 converged by all
  three: far max 0.0331 / 0.0322 / 0.0984, median 3.01e-05 / 7.40e-05 / 8.84e-05.
- no fit (weight 1/2): 108 / 76 / 107 of 108 (two with floor lost F_break@1000, also lost without).
- In bank, through and above critical (U_Fr1.05 to 2, S, W_Fr1.5, W_waves_Fr1.3, L_Fr1.3_drowned,
  Q_rises_Fr1.3), fit: the floor per part gives the divided floor's errors to the printed digits at
  every spacing (e.g. S_Fr2_to_1.2 at 10 m: far 0.003686, all 0.4057 both).
- Over the banks, fit: F_break 10 m far 9.376e-06 (divided) / not converged (two) / 1.007e-05 (two
  with floor); F_jump 10 m 3.477e-04 / not converged / 1.035e-03; F_break 100 m 1.25e-05 / 3.08e-06 /
  7.20e-03; F_jump 100 m 8.3e-07 / 5.9e-05 / 1.76e-03.
- The far max 0.0984 is F_banks_fall at 1,000 m with the fit, where NO part is floored (0 / 0
  nodes): two flows without the floor 0.01148. The difference is the floodplain row's weight, 1/2
  under the floor against mirrored without it, on 1,000-m cells (the reason the two-flow agent
  mirrored it). A cost of the weight-1/2 choice on long cells, measured on this one case.

### In evolve (evolve_cases.py; evolve_step5.out, evolve_cobble.out; width mode "dynamic", no fit)
The floor per part does NOT carry either case; it stalls or fails as two flows without it do.
- Fifth step after the cut (f 1e-3): parts per step after the cut 18, 2, 2, 1 then FAILED (divided
  with floor: 40 failed solves in step 5, "does not converge ... supercritical in 1 cells (first:
  19)"); two flows without floor 31, 4, 2, 2 then StepStalledError at 0.0204 of step 5 (186 failed
  solves); two flows with floor 31, 4, 2, 2 then StepStalledError at 0.0204 of step 5 (187 failed
  solves, part 1.71e-06 yr). Steps 1 to 4 identical in parts with and without the floor.
- Aggrading cobble (1-yr steps): all three fail the first step. Divided with floor: "does not
  converge ... supercritical in 10 cells", 25 failed solves, 16.7 s. Two without floor: "does not
  converge ... supercritical in 6 cells", 92 failed solves, 239.9 s. Two with floor: StepStalledError
  at 0.048 of the step (100 parts, 70 failed solves, 535.1 s).
- Beaver Y: NOT run (the coordinator asked for modest runs; two flows alone took 1024.7 s to its
  step-6 stall in the two-flow agent's run).
Interpretation (hypothesis, not tested): in both cases the divided channel with its floor fails too,
so the stalls are not the lack of a floor in two flows; where and why the coupled solve stalls is
not diagnosed here.

## Sits with the approved depth-weight build (AW: no mirrored floodplain weight when the split
weight is on; fitted weights lagged per solve)
The weight 1/2 for the floodplain row under the floor was chosen because the floor's n_f is derived
for that weight and a mirrored fitted weight below 1/2 makes the row amplify a stiff departure.
A build that drops the mirror when the split weight is on removes the reason for this special case
there: if that build gives the floodplain row a weight >= 1/2 (its own fitted weight, or 1/2), the
floor's n_f should then carry that row's own weight, (w_f - 1/2) L s_f, which is stabilizing and
vanishes at the onset as well (n_f -> +infinity, not -infinity, as y -> 0 at Q_f held) - not yet
checked. A weight lagged per solve is a constant within the solve, independent of Q_p, so
n_p = 1 - Q_p^2 c_p(h) and the exact dD/dQ hold unchanged; the fitted path would then take c_p with
the lagged w (no psi(h) inside), and the closed form applies wherever the lagged w = 1/2. Proposal:
when the two builds meet, `_floor_floodplain_half` goes, and the floodplain floor takes its row's
weight wherever that weight is >= 1/2.

## Proposals for AW
1. The floor per part as built: each part's own n with its discharge held; D through Q_p exact.
2. The floodplain's floor at w = 1/2 (the mirrored fitted weight makes D_f jump at the onset).
3. The floodplain row's weight 1/2 under the floor (stability of the coupled step), to be replaced
   per the section above when the depth-weight build lands.
4. Open: the sheet with a slope break (S 0.002 above, 0.006 below the middle, 10-m cells) converges
   from the normal-depth start in 4 iterations but not from 1.3 x: Newton dries the lower floodplain
   (y = 0 at node 200 by iteration 2), floors the in-bank channel there, and its step grows to 1e7
   (Jacobian near singular) after 8 iterations. Not diagnosed further.

## Merged with feature/dynamic-width at dd0ab8a (2026-12-07, later)
Since dc8a5ab two flows had taken on floodplain relief, the split weight (`split_weight="fitted"`),
the level junction and a per-part Froude fade (`_felt_two`), and the scaled form
(`_parts_two_scaled`). The merge commit (0e5defa) says how each of its six conflicts was resolved.
Each combination with the floor per part, as now built:
- LEVEL JUNCTION AND THE LEVEL AT BASE LEVEL: built. `_felt_two(..., floor)` lowers the felt channel
  level by the node's own channel floor at the felt depth hv and Q_c (`_floor_felt_two`), with its
  derivative in the depth below, as the divided channel lowers the level's energy by the node's D.
  Tests: in bank equal to the divided level junction with its floor to 1e-9 m (harness Y, sup/sub/sup
  and sub/sub/sup, fit and none; measured 2.5e-12 and 6.8e-11 m without the fit, the floor acting on
  20 and 10 nodes); the rows' Jacobian against central differences with the floor acting in the
  felt section (harness and over-bank band states, light Y raised; fade 0 and 0.3; both forms).
- SCALED FORM: built. Both forms now report dQf_dh, dQf_ds, and one helper (`_floor_parts_two`)
  floors either form's parts. Checked first: the scaled levels are h + Q_p^2 / (2 g A_p^2) to 4e-16.
  Tests: scaled and plain solves with the floor equal to 1e-10 m (F_break, F_backwater, 100 m; fit
  and none; measured 1.0e-13 m on F_break), and the scaled Jacobian with the floor acting.
- RELIEF: refused with the floor (ValueError naming relief). The floodplain with relief is not a
  rectangle: its surface width is W dy/dh and its area W y(h), so n_f = 1 - Q_f^2 T / (g A^3) holds but
  the closed form of `_floor_part_rect` does not. A numeric floodplain floor (as the fitted channel's)
  would carry it; not built.
- SPLIT WEIGHT: refused with the floor (ValueError naming split_weight). Under it both rows take the
  split's weight 1 - psi_s on the upper node plus the mean-slope term kb (S_bar(j) - S_bar(down)),
  which couples the parts' friction; the floor's n_p (one part, its own weight) is not derived for
  that. Without the floor nothing changed (test).
After the merge, defaults unchanged: default-run hash (hash_default.py, extended to two flows
without the floor under the level junction, the scaled form and the split weight; .out) equal at
dd0ab8a and on the merge: divided f5f6f037..., two flows 074bacd6.... Full suite on the merge
(`python tests/run_tests.py -j 3`): "all: 875 passed, 0 failed, 0 skipped or expected to fail, in
657 s".
Bites (bite_merge.py, .out): each new test fails under its fault, except the felt floor's
derivative on the in-bank harness band at fade 0, where the felt level does not move with the depth
below (critical energy of a fixed Q_c); at fade 0.3 and over the banks it bites.

### How the floodplain row at 1/2 folds into the approved depth-weight build (proposal, not built)
AW approved a build that removes the mirror when the split weight is on and holds the weights lagged
per solve. A weight held through a solve is independent of the state, so for each row's own weight
w_p: n_p = 1 - Fr_p^2 + (w_p - 1/2) L s_p = 1 - Q_p^2 c_p(h) with c_p of the depth alone, D_p and the
exact dD/dQ as built, with the lagged w_p in place of psi(h) in `_floor_c_channel` (simpler: no
psi(h) inside the scan) and the closed form wherever w_p = 1/2. The 1/2 row was needed only because
the mirrored weight was below 1/2: then D_f jumps at the onset by (w_p - 1/2) L sigma^2 and a stiff
mode is amplified by -(1 - w_p) / w_p. Proposal: with the depth-weight build, (1) drop
`_floor_floodplain_half`; (2) each part's floor takes its own row's lagged weight where that weight
is at least 1/2, and the row's weight is held at no less than 1/2 under the floor (the one condition
the floor's derivation needs; at or above 1/2 the friction term is stabilizing and vanishes with K_f
as n_f -> +infinity at Q_f held); (3) the mean-slope term of the split weight is the open piece: it
couples the parts' friction and would need the 2 x 2 step (M, R of the derivation above) rather than
a per-part n before the floor is allowed with it.

## With the corrected fitted length (2026-12-08)
The refusal of the floor per part with `_fit_length = "exact"` is gone: the channel's fitted floor forms psi
from X / (kappa L S), X of the node's discharge shared by conveyance, so n_c = 1 - Q_c^2 c_c(h) and the
exact dD/dQ_c hold as derived above (docs/analysis-floor-exact/NOTES.md).
