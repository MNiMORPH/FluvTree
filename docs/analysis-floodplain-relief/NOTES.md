# Floodplain relief: where it is used, refused and failed, and what returns it (2026-12-07)

STATUS: COMPLETE (2026-12-07; suite 724 passed; relief 0 bit-identical to 4143c3c)

AW, 2026-12-07: "Attempt to return the floodplain relief option. Note where it causes errors and why; if
this is not recorded, discuss." Worktree `~/models/FluvTree-relief`, branch `feature/floodplain-relief`
from `feature/dynamic-width` at 4143c3c.

Relief here is the private trial `EvolvingChannelSolver._floodplain_relief = s` [m]: the floodplain's
elevations spread evenly over the bank top plus and minus s, each band flowing (and carrying load) at its own
depth, as a wide flow.

## 1. What 2026-12-04's "this caused errors" refers to

AW's message (session transcript, 2026-12-04 07:16 UTC): "Currently, do not use floodplain relief. This
caused errors. Just use the different roughness and channel in floodplain and use dboard. We can bring back
relief later." It answered my description of three floodplain options for the fixed-channel flow suite
(07:10 and 07:11 UTC), in which relief had not been run. No commit of 2026-12-03 or 2026-12-04 records a
run with relief (the one file of those days that names it, `analysis-two-bands/REPORT.md`, lists relief as
not covered). So the errors he meant are, most likely, the ones recorded from 2026-11-29 (section 3), and
nothing more specific is recorded. One more is certain from the code, whether or not he met it: since
2026-12-03 a run with relief cannot take a step at all (section 2, R1).

## 2. Where relief is used, refused and ignored in the solver (read at 4143c3c)

Used:

- `_flow`: the floodplain's area, mean depth `y = (up^2 - dn^2) / (4 s)` and conveyance
  `K_f = K_fp W (up^(8/3) - dn^(8/3)) / ((16/3) s)` (`up = max(h - H + s, 0)`, `dn = max(h - H - s, 0)`),
  bands as wide flows (no hydraulic radius whatever the closure's `hydraulic_radius`); `R_f` is the depth
  that gives that conveyance at that area. `_flow` serves `_hydraulics_plain`, the floor's `_floor_raw`
  (plain branch), `_face_depth` (plain), `_froude_parts` and `solve_flow`'s outputs.
- `_section`: the floodplain's load as the mean over the bands of the law at each band's depth (16-point
  Gauss), at the floodplain's slope `S_p`; with `channel_blend` only, the bank that the bank laws see is
  the mean height of the floodplain above the bed.
- The exchange `X ~ (h - H)` is unchanged: the mean floodplain elevation of an even spread is the bank top,
  so `H` is the mean floodplain height above the bed either way.

Refused:

- `_faces` under `_face_rule = "law"`, the default since 2026-12-03: `NotImplementedError("_face_rule 'law'
  with floodplain relief")`, added with the rule itself in b92a069 (2026-12-02) because the face carries
  the floodplain's depth and applies the flat-floodplain law to it. **Since 2026-12-03 no run with relief
  can take a step** (reproduction R1 below).
- `flow_parts="two"`: `_check_two` raises `ValueError('flow_parts="two" is not written for a floodplain
  with relief')`, added with the option in aa87892 (2026-12-07) because `_geometry_two` writes the
  floodplain's conveyance and its exact derivatives for a flat floodplain.

Fallback, and a hidden inconsistency:

- `_hydraulics_scaled` returns the plain form with relief (2144a5d, 2026-12-05). But `_conveyance_scaled`
  and so `_face_depth_scaled` ignore relief: with `hydraulics_form="scaled"` the depth at a face (rule
  "section") and of a forming channel (`_nucleus`) is that of a flat floodplain while the section that
  then uses it has relief (R4 below: face depth 0.6276 m where the section with relief carries the
  discharge at 0.5974 m; the section's friction slope at the face depth 0.00397 against the 0.005 asked).

Ignored:

- The starting channel (`_read_initial_channel`), dynamic and fixed width: relief is a private attribute
  set after the constructor has already found the start, so the start never sees it; and if it did, the
  start's depth is the closure's rectangular normal depth (`flow_depth_fixed_width`), not the section's.
  R3 below: with the start of a flat floodplain and relief 0.1 m the bank stress is 0.98970 of its
  threshold, no widening, narrowing 2.943e-06 m/s (the CHECKLIST item 4's "0.99"); 0.2 m: 0.84780.
  R5: a held channel (F_uniform_mild, banks 0.5 m) with 0.3 m of relief starts at a friction slope of
  0.9147 of the bed slope (not in normal flow).
- The Rouse layer (`top`, `lift`) uses the bank top; the floor's scan is centered on the in-bank critical
  depth; the overbank flag is `y > 0` (true from H - s up). None of these is an error; listed for
  completeness.

Reproductions (`repro_before.py` in the session scratchpad, copied as `repro_before.py` here;
output `repro_before_output.txt`): R1 `NotImplementedError`; R2 `ValueError`; R3 to R5 as quoted.

## 3. Recorded failures, with their causes where recorded

All recorded runs with relief are of 2026-11-29, on the gravel test river (D 0.03 m, Q 100 m3/s, valley
500 m, slope 0.005, supply doubled; `analysis-gravel-threshold/`), under solver states that have since
changed (a seed channel, the face rule "section", the Rouse partition, the switch, the blend; most removed
on 2026-12-04):

| When (2026-11-29) | Recipe | Relief that failed or stalled | Recorded cause |
|---|---|---|---|
| first trial (`relief_*.txt`, README of `analysis-doublemanning-irregularity`) | seed, rate exchange, banks 0.07 yr | 0 (78 yr), 0.03 m (70 yr), 0.2 m (32 yr); instant banks 0.1 m (144 yr), 0.2 m (14 yr) | not explained ("why 0.03 m is too little, why 0.2 m fails ... why instant banks do worse") |
| width relaxed (`width_relaxed*_s*.txt`) | seed, relaxed width | 0.03 m (100 yr); no relief (105 yr) | the failed solves end in the energy row at a corner of the residual where a channel sits at its least width (`stuck_scan_s0.txt`, no relief; 0.03 m "the same") |
| capacity partition (`partition_*`) | no seed | 0.1 m (15 yr) | slow, not failed: the head channel narrows to 8.9 m, then its width swings (`head_capacity_s0.1.txt`) |
| relief erase switch (`relief_erase_*`) | bank <= s erased | 0.05 m (47 yr), 0.2 m (53 yr), 0.3 m (55 yr) | not diagnosed; the switch was replaced the same day |
| blend (`blend_capacity_*`, `gone_capacity_*`) | `channel_blend` | all reliefs slow (17 to 54 yr) | not diagnosed; blend set aside by AW, now an option, off |
| CHECKLIST item 1 | switch | 0.2 m flickering cells in the first decades | the open-or-closed switch (since removed) |
| CHECKLIST item 3 | switch | 0.03 m (stalls near 100 yr), 0.3 m (banks to about 5 m, fails within 20 yr) | not examined |
| CHECKLIST item 4 | any | every relief | the start ignores relief (now reproduced: R3) |

Reading (hypothesis, marked): the one cause recorded for relief as such is the start out of balance (item 4);
the stalls at 0.03 m share their recorded cause with the flat floodplain (the least-width corner); the rest
were never diagnosed and were measured under machinery that no longer exists. The refusals of section 2
are the errors a run with relief meets today.

## 4. What returns relief (built; commits on `feature/floodplain-relief`)

Every change leaves relief 0 bit-identical: a hash of the default paths (the gravel river's start and three
1-yr steps in the plain and the scaled forms; `solve_flow` on F_uniform_mild, F_backwater and F_banks_fall,
plain and rough with Debord; the two-flow solve on two of them) is
`00e4ba22...7835` at 4143c3c and after each commit below (`default_hash.py`).

1. f98057a: `_floodplain_relief` is also a private constructor keyword, so the start can see it (the
   attribute set after construction still works for everything but the start). Public name proposed for
   when AW decides: `floodplain_relief`, in meters, the even spread.
2. add49bc: the starting channel with relief is in normal flow in the whole section: the depth at which
   channel and bands carry the discharge at the bed's slope (bankfull: the water at the floodplain's mean
   elevation, H = h; or under a given thalweg). Dynamic width: the width law's balance is then found as
   before. Gravel river at the start, cell 0: widening and narrowing both 5.2660e-06 m/s at reliefs 0,
   0.03, 0.1, 0.2 and 0.3 m, friction slope over the bed's 1.000000; the balance width falls with relief,
   93.037, 92.556, 89.431, 81.365, 69.443 m (the bands carry part of the water), at the same depth,
   0.6276 m. Held width (F_uniform_mild): friction slope over bed slope 1.000000 at 0, 0.1 and 0.3 m (it
   was 0.9147 at 0.3 m).
3. 70a23fa: the three-cell face (rule "law") with relief: the depth over the bank top is carried to the
   face as before, and the floodplain's law is applied there as at a cell, the mean over the bands. In a
   uniform reach the faces' loads equal the cells' to 3e-13 (relief 0.1 and 0.3 m); the Jacobian of the
   whole system matches central differences on the uneven sand state at relief 0.5 m (largest block
   error 8.6e-6 of the block, as at relief 0).
4. 523aec3: the scaled hydraulics with relief (ratios of the bands' depth and conveyance to the
   channel's); the fallback removed. Scaled and plain agree to 1.3e-15 in S, S_c, S_p, velocity head,
   phi, u and R_f, and the face depths to 4.4e-16, with and without Debord (relief 0 and 0.2 m).
5. dc94615: the two flows with relief: `_geometry_two` takes the bands' conveyance, area and g2 with exact
   derivatives (K_f equal to `_flow`'s to 6e-16 with Debord; derivatives within 2e-8 of central
   differences); the flow rows' Jacobian matches differences to 1e-9 on F_banks_fall (plain),
   F_backwater (rough, Debord) and F_uniform_steeper (Debord) at relief 0.2 m, with and without the
   fitted weight. The refusal removed.
6. 7fdaab1 (found on the way): the bands' load was a 16-point Gauss mean over the whole range of the
   bands, whose integrand has a corner at the water's edge. Against a direct mean over 400,000 bands
   (relief 0.2 m, depth over the bank top -0.19 m, 0.01 m above the lowest band): 36 % low with the
   tapered Wong-Parker law, 6 % high with the sand law; 1.7e-3 at -0.15 m. Bands also switched on one at
   a time as the water rose, which put 16 corners into the floodplain's load against depth. Now the 16
   points lie over the wet part alone: within 4e-8 of the direct mean at every depth tried. (Conveyance
   was always closed form: within 3e-10 of the direct mean.)

## 5. Tests (`tests/test_floodplain_relief.py`, 15; suite 723 passed, 708 before)

Each reads the quantity the mechanism changes, and each was shown to fail with its mechanism broken
(`bites.py`, output `bites_output.txt`; the solver file restored byte for byte after each):

| Test | What it reads | Broken by | Result broken |
|---|---|---|---|
| relief 0 bit-identical to 4143c3c | arrays from a checkout of 4143c3c (`make_golden.py`): gravel start and 2 yr; `solve_flow` on F_backwater, divided and two flows | `_face_log_floor` 1e-12 to 1.1e-12 | fails |
| conveyance and load against a direct mean over the bands | `_flow`'s K_f and `_section`'s Q_f against 100,000 bands (sand, relief 0.5 m), within 1e-6; K_f as up^(8/3) at the onset | the old 16 points over the whole range | fails (0 against 3.0e-9 at 1 mm over the lowest band) |
| law face equals cells, uniform reach | face Q_c and Q_f over cell Q_c and Q_f (sand, relief 0.1 and 0.5 m, water 0.5 m over the banks), within 1e-11 | the face applies the flat floodplain's law | fails |
| Jacobian with relief | every block against central differences (sand, relief 0.5 m, uneven state), within 2e-3 of the block | the face's partial in the depth dropped | fails |
| start at the width law's balance | k_w W over k_n N, and S_f over the bed slope, within 1e-9 (gravel, 0.1 and 0.3 m); held width S_f over S_0 | the start at the rectangular depth | fails (0.0743) |
| scaled equals plain | every key of the section and the face depth, within 1e-13 (relief 0.2 m, rough floodplain, with and without Debord) | the scaled ratios without relief | fails |
| two-flow rows' Jacobian | against differences, within 1e-6 (F_banks_fall plain, F_backwater rough with Debord; relief 0.2 m) | dg2 halved | fails |
| two flows in normal flow split by conveyance | share = K_f / K_t within 1e-12, one friction slope, depths of the divided channel (F_uniform_mild, relief 0.2 m, rough with Debord) | `_geometry_two` without relief | fails (0.0073) |
| a run with relief takes its steps | five steps of 0.01 yr through the default face, each conserving bed material | the face's refusal restored | NotImplementedError |

## 6. Measurements against relief 0

### 6.1 The Beaver junction: does relief remove the bank-top false control? (`beaver_relief.py`, output `beaver_relief_output.txt`)

The Y of `analysis-whitewater-junctions/ybw_flow_diag.py` with its arguments (93.63 0.00088 5.93 0.00238
0.00096 up), its state built as there and handed over with `resume=True`, so that beds, banks and widths are
the same at every relief. The Beaver Creek node at the junction (node 9): b 15.0 m, bank 0.427 m, valley
500 m, Q 5.93 m3/s; the channel's critical depth lies 0.1757 m under the bank top.

Measured: the local minima of the divided section's specific energy (all of the velocity head with its
coefficient, the solver's form) between 0.3 m under and 0.4 m over the bank top, in steps of 0.1 mm:

| Relief | Minima of E (depth over the bank top) | dE/dh < 0 over |
|---|---|---|
| 0 | -0.1761 m (E 0.37687 m) and **+0.0193 m (E 0.47147 m)** | -0.300 to -0.176, and **+0.0063 to +0.0193 m** |
| 0.02 m | -0.1761 m (E 0.37687 m) | -0.300 to -0.176 |
| 0.05 m | -0.1761 m | -0.300 to -0.176 |
| 0.10 m | -0.1761 m | -0.300 to -0.176 |
| 0.20 m | **-0.1210 m (E 0.35069 m)** | -0.300 to -0.121 |

dE/dh at 1 cm over the bank top: -0.111 (no relief), 0.122 (0.02 m), 0.390 (0.05 m), 0.740 (0.10 m),
0.955 (0.20 m). The flow solve on the Y converges by all three methods at every relief; at node 9 no part is
supercritical and the floor acts nowhere, at relief 0 as at the others (criticality is now judged part by
part). Node 9's depth over the bank top, divided method: +0.0097 m (0), +0.0074 (0.02), 0.0000 (0.05),
-0.0153 (0.10), -0.0511 m (0.20); two flows: +0.0090, +0.0063, -0.0019, -0.0190, -0.0602 m.

Reading (hypothesis): a relief of 0.02 m, 5 % of this bank, already removes the second minimum, the false
control of the divided method just over the banks, and leaves the channel's own critical depth where it is.
A relief larger than the distance from the bank top down to the channel's critical depth (0.2 m > 0.176 m
here) puts floodplain bands into the range where the channel's flow is near critical: then the section's
least specific energy itself moves up (by 5.5 cm here). There is then one minimum, not two, but it is not
the channel's.

### 6.2 The gravel filling run, 300 yr (`gravel_relief_run.py`, outputs `gravel_relief_s*.txt`)

The run of `analysis-gravel-threshold` (gravel test river, tapered Wong-Parker, Xi 0.01, banks widening in
0.07 yr, supply twice the closure's load, 0.01695 m3/s; steps of 1 yr) under the present defaults (face
rule "law", capacity partition, width relaxed, no seed, the standard step), relief given to the
constructor. Six runs together on a shared machine, so the times are indicative only.

| Relief | Reached | Wall time | Parts | Failed solves | Erased, formed | Cells without a channel at 300 yr | Widths at 300 yr | Banks at 300 yr |
|---|---|---|---|---|---|---|---|---|
| 0 | 300 yr | 268 s | 339 | 37 | 10, 7 | 3 (head among them) | 0 to 98.6 m | 0 to 0.636 m |
| 0.03 m | 300 yr | 327 s | 347 | 45 | 5, 3 | 2 | 0 to 100.4 m | 0 to 0.633 m |
| 0.05 m | 300 yr | 115 s | 312 | 10 | 1, 0 | 1 | 0 to 101.7 m | 0 to 0.645 m |
| 0.10 m | 300 yr | 88 s | 307 | 7 | 2, 0 | 2 | 0 to 95.5 m | 0 to 0.635 m |
| 0.20 m | 300 yr | 190 s | 337 | 34 | 1, 0 | 1 | 0 to 84.6 m | 0 to 0.676 m |
| 0.30 m | 300 yr | 208 s | 343 | 39 | 0, 0 | 0 (head 59.26 m wide, bank 0.3763 m) | 39.8 to 73.3 m | 0.376 to 0.766 m |

No run failed. The failed solves cluster in the first 20 yr in every run (e.g. 0: 34 of 37 by 20 yr; 0.3 m:
36 of 39), when the head channel fills (it is erased in the first year at 0 to 0.1 m, by 5 yr at 0.2 m, and
never at 0.3 m).
The recorded failures of 2026-11-29 do not recur under the present defaults: 0.03 m no longer stalls near
100 yr (300 yr reached, 1 failed solve after 20 yr), and 0.3 m no longer fails within 20 yr (its highest
bank is 1.57 m at 1 yr, against about 5 m recorded, and 0.77 m at 300 yr).

Reading (hypothesis): relief of 0.05 to 0.1 m (0.08 to 0.16 of the starting bank) is again the cheapest
range, as on 2026-11-29, but now nothing fails without it. The channel the model builds still depends on the
relief (largest width at 300 yr 101.7 m at 0.05 m, 73.3 m at 0.3 m; only at 0.3 m does the head keep its
channel), so its size is physics to choose, not a numerical device (CHECKLIST item 9).

### 6.3 The fixed-channel over-bank cases (`fixed_relief_flow.py`, outputs `fixed_relief_flow_plain.txt`, `fixed_relief_flow_rough_debord.txt`)

The seven F_ cases, nodes 1,000, 100 and 10 m apart, reliefs 0, 0.1 and 0.3 m (the low banks of the cases
are 0.5 and 0.3 m; the reliefs are mine), plain floodplain and rough with Debord. Three methods: "floor"
(solve_flow's defaults, floor 0.1, fitted weight 10/3), "nofloor" (the fitted weight alone), "two" (two
flows, the fitted weight). The reference: the HEC-RAS method on 2-m nodes with the divided section with
relief (`relief_cases.ReliefSection`, equal to the solver's own section to 2e-15 in S and E). Cases of 7 with
one answer from two starts (1.0 and 1.3 times the start's depths):

| Form | Relief | floor 1000 / 100 / 10 m | nofloor 1000 / 100 / 10 m | two 1000 / 100 / 10 m |
|---|---|---|---|---|
| plain | 0 | 7 / 7 / 7 | 7 / 7 / 4 | 6 / 7 / 5 |
| plain | 0.1 m | 7 / 7 / 7 | 7 / 7 / 4 | 7 / 7 / 5 |
| plain | 0.3 m | 7 / 7 / **6** | 7 / 7 / 5 | 7 / 7 / 5 |
| rough, Debord | 0 | 7 / 7 / 7 | 7 / 7 / 5 | 7 / 7 / 5 |
| rough, Debord | 0.1 m | 7 / 7 / 7 | 7 / 7 / 5 | 7 / 7 / 5 |
| rough, Debord | 0.3 m | 7 / 7 / 7 | 7 / 7 / **7** | **6** / 7 / 5 |

Far from changes and jumps the floored divided method matches the reference with relief as without it (largest
far error at 10 m, plain: 0.0003 at 0 and 0.1 m, 0.0000 at 0.3 m over the six that converge; rough with
Debord: 0.0001 at each). The two flows differ from the
divided reference by 0.0018 to 0.0033 of the depth far from changes at 10 m (they are not the same model). Relief
moves the depths by up to 0.0163 m in uniform flow at 0.3 m (F_uniform_mild), 0.0282 m where the banks fall,
and 0.1178 m at F_break's break (100 m nodes).

Where relief changes the outcome:
- **Worse: plain floodplain, F_jump, 10-m nodes, floor, relief 0.3 m** (and 0.25 m; 0.1, 0.2 and 0.28 m
  converge; `fjump_probe*.py`). Diagnosed: Newton converges in every pass (9 to 36 residual evaluations,
  residual 3e-12); what fails is the floor's anchor iteration (`_flow_only`: the solve is repeated with the
  floor anchored at the last answer until the depths stop moving, at most 50 passes). Each pass moves a
  disturbance of 0.11 m about 20 nodes upstream through the supercritical upper reach. Given 200 passes it
  settles after 53, but on the wrong branch: the upper reach at 0.4089 m, subcritical (critical depth 0.3812
  m there), against the reference's supercritical 0.2953 m (the first pass's answer, which was right). The
  same at relief 0.2 m settles in 2 passes on the right answer (0.3170 m). Reading (hypothesis): with relief
  of 0.83 to 1 of the bank, floodplain bands are wet over the whole range between the supercritical normal
  depth and the critical depth, so the floor's ranges where its stability quantity is below 0.1 change
  shape there, and the anchored offset lets nodes cross from the supercritical branch to the subcritical
  one, one front at a time. Not built: a fix (the anchor iteration is the floor's, AW's of 2026-12-05).
- **Worse: two flows, rough with Debord, F_jump, 1,000-m nodes, relief 0.3 m**: two answers 1.1 m apart. At
  relief 0 the plain floodplain has the same (0.89 m apart) and relief 0.1 and 0.3 m remove it there; a
  property of the two flows at a jump on coarse nodes, which relief moves between forms, not one it causes.
- **Better: rough with Debord, no floor, 10-m nodes, relief 0.3 m**: all 7 converge (5 at 0 and 0.1 m;
  F_break and F_jump fail without relief).

### 6.4 Two flows with relief in the coupled system

The coupled system of `evolve` with two flows (the Beaver Y of `test_two_flow.py`), relief 0.1 and 0.3 m set
on the state as handed over: its Jacobian matches central differences to 9.0e-08 and 1.15e-07 of the largest
entry (6.97e-07 at relief 0; the test's bound is 1e-5). Test added
(`test_the_coupled_two_flow_jacobian_with_relief_matches_differences`); it fails with the law face's partial
in the depth or the slope dropped, and passes with the exact derivatives of `_geometry_two` broken, since the
coupled system differences the two flows' section terms itself (those derivatives are read by the flow rows'
test).

## 7. Where relief still causes errors, and why

1. **The floored flow solve at a jump with very large relief** (6.3): F_jump, plain floodplain, 10-m nodes,
   relief 0.25 and 0.3 m (0.83 and 1 of the 0.3-m bank). Newton converges; the floor's anchor passes do not
   settle within 50, and with more they settle on the wrong (subcritical) branch upstream. The cause is in
   the floor's anchor iteration, which relief exposes; not fixed here. Reliefs up to 0.2 m (0.67 of the bank)
   and rough with Debord at 0.3 m are not affected.
2. **Ground below the bed where the bank is lower than the relief (H < s).** The lowest bands then lie
   below the channel's bed. Nothing fails (the section is finite and continuous, and the scaled form takes
   the floodplain's ratios as zero at depth zero, the flat floodplain's limit), but it is not a floodplain:
   it happens in every channel that fills (H passes through s on its way to 0) and in every cell without a
   channel (H = 0, a corrugated surface about its mean). A question of the shape, for AW (section 8).
3. **The relief changes the channel the model builds** (6.2), and a relief deeper than the distance from
   the bank top down to the channel's critical depth moves the section's critical depth (6.1: by 5.5 cm at
   0.2 m on the Beaver bank). Neither is an error of the code; both make the size physics, not a numerical
   device.
4. Not changed and not run with relief: the Rouse partition's layer above the banks (held and deprecated;
   it uses the bank top), and `channel_blend` (its bank seen is the bands' mean height above the bed).

Every refusal of section 2 is gone, and the inconsistency of the scaled face depth with it. What a run with
relief met before these changes (section 3: the start out of balance; the 16-point load's corner; since
2026-12-03 the face's NotImplementedError) is what these changes remove.

## 8. Decisions for AW

1. **Shape.** An even spread of the floodplain's ground over the bank top plus and minus s (what the
   doublemanning fit used, and what is built). Others would be a different `_wet_bands` and closed forms.
2. **Size, and in what units.** Now a height in meters, one value for the whole network. The evidence:
   the Minnesota River record allows up to about 0.2 of the bank height and does not require it; 0.02 m (5 %
   of the Beaver bank) already removes the divided method's false control there; 0.05 to 0.1 m (0.08 to 0.16
   of the gravel bank) is the cheapest range on the gravel run; relief above the depth from the bank top to
   the channel's critical depth moves the critical depth; relief of 0.83 of the bank or more breaks the floored
   solve at F_jump. A fraction of the bank height (s = r H) would scale with every channel and also settle
   section 7, item 2 (bands never below the bed); it would make s a state, which the derivatives would
   then carry.
3. **Public or not.** Proposed: `floodplain_relief` [m], default 0, documented as the even spread; now the
   private keyword `_floodplain_relief` (and the attribute).
4. **The floor's anchor iteration at F_jump** (section 7, item 1): whether to look into it now (it is the floor's, and
   relief only exposes it).

### 6.5 Instant banks (widening time 1e-6 yr; `gravel_relief_Tw1e-6_s*.txt`)

Recorded on 2026-11-29: "instant banks do worse with relief" (980 yr at 0, 144 yr at 0.1 m, 14 yr at 0.2 m).
Now, three runs together, 600 s each, at most 300 yr:

| Relief | Reached | Wall time | Failed solves | Erased, formed | At the end |
|---|---|---|---|---|---|
| 0 | 300 yr | 206 s | 26 | 6, 0 | head without a channel; banks 0 to 0.835 m |
| 0.1 m | 300 yr | 150 s | 9 | 7, 0 | head without a channel; banks 0 to 0.925 m |
| 0.2 m | 155 yr (budget) | 624 s | 49 | 2, 1 | head 97.76 m wide, bank 0.1548 m; banks 0 to 1.038 m |

No run failed. At 0.2 m the run is slow, not failed (24 failed solves by 20 yr, 49 by 155 yr): the head keeps
a channel with a bank of 0.145 to 0.155 m, under the relief, which widens from 43.37 m (20 yr) to 97.76 m
(155 yr). Reading (hypothesis): that is section 7, item 2, a channel whose bank is lower than the relief;
not examined further.

## Rerun of F_jump with today's code (main session, 2026-12-08)

`fjump_rerun_2026-12-08.py`, `.out`: F_jump, plain floodplain, 10-m nodes, floor 0.1, fit 10/3. With the floor
derived again for the corrected length and the anchor below the lowest range set at that range's top
(docs/analysis-floor-exact/NOTES.md, acf4984), every relief from 0 to 0.3 m converges, under "exact" and
"section" alike, and the upper reach stays on the supercritical branch: at x = 5,000 m 0.3435, 0.3347,
0.3170, 0.3066 and 0.2953 m at relief 0, 0.1, 0.2, 0.25 and 0.3 m (0.2953 m is the first pass's answer at
0.3 m that the old anchor passes had left for the subcritical 0.4089 m). Section 7 item 1 is resolved by the
anchor change; nothing further built.
