# Floodplain relief: where it is used, refused and failed, and what returns it (2026-12-07)

STATUS: IN PROGRESS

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
