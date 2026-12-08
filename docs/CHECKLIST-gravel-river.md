# Checklist: finishing the gravel river (held for AW, 2026-11-29)

AW, 2026-11-29: "Turn these 6 tasks to finish the gravel river, 4 physical questions, and 3 items after the gravel
river into an enumerated checklist that you hold for me, as you have before. We will walk through these one at a
time."

Held by Claude. Items are taken one at a time, in AW's order; an item not yet reached is pending, not declined.
State of the solver when written: b9947f0 (tapered transport law; seed from Manning's n at 20:1; exchange as a
relaxation; open or closed state of each cell switched between steps; floodplain relief as a trial switch). The
evidence behind each item is in `analysis-gravel-threshold/DIAGNOSIS.md` and
`analysis-doublemanning-irregularity/README.md`.

## To finish the gravel river

- [ ] **1. Flickering cells.** A few cells close and reopen repeatedly as the sediment wave passes: flat
  floodplain, 70 to 130 yr (226 of 229 closings, 205 of 240 s); relief 0.2 m, the first decades. To try (AW's
  suggestion): forecast closings from the fill rates at both ends of a step, and forecast reopenings.
- [ ] **2. A test that runs a filling river.** The suite has none; the wrong first form of the relaxed exchange
  (adb8b3a) passed it and slowed the filling runs eightfold.
- [ ] **3. The two floodplain reliefs that fail.** 0.03 m (stalls near 100 yr); 0.3 m (banks grow to about 5 m;
  fails within 20 yr; not examined). Both were measured with the ground spread over the bank top plus and minus
  s, before 2026-12-08. The default 0.1 m stalled on small rivers with that shape (P4); with the ground from the
  bank top to 2 s above it, Beaver Creek's reach and the gravel confluence with the fitted friction weight each
  take one part per step (docs/analysis-relief-floor/NOTES.md, P9).
- [ ] **4. The starting channel with relief.** It is found as for a flat floodplain, so a run with relief starts
  out of balance (bank stress 0.99 of its threshold; narrowing and no widening).
- [x] **5. Relief as an option.** Decided (AW, 2026-12-08): the public `floodplain_relief`, the even spread
  from the bank top to 2 s above it (AW, 2026-12-08: "Ground above bank top makes sense"), default 0.1 m, with the relief floor on by default (`relief_floor`; bank height >= s, width >= 20 s);
  `floodplain_relief=0` is the flat floodplain. Tests: tests/test_floodplain_relief.py, tests/test_relief_floor.py
  (docs/analysis-relief-floor/NOTES.md).
- [ ] **6. Cleanup of trials that failed** (in the solver, off): the bank-height bound rounded over a height; the
  narrowing fade; narrowing at the start-of-step width; the width in parts of a step. Also the older ways kept
  for comparison (`_switch_between_steps = False`, `_exchange_relaxed = False`): keep or remove.

## Physical questions for AW (none blocking)

- [ ] **7. The seed's depth and Manning's n.** `k_s = (8.1 g**0.5 n)**6`: 0.19 m at n = 0.030, 4.2 m at 0.050,
  266 m at 0.100. It needs a limit before use with a vegetated floodplain.
- [ ] **8. The narrowing law.** It divides by the bank height and has no limit from the load the channel carries
  (1,500 m of width per year on a 4-m notch with 0.2-m banks). AW: it exists "only in my theory with limited
  testing. We can provide a simpler narrowing rule."
- [ ] **9. The size of the floodplain relief as physics.** The channel the model builds depends on it (head
  channel at 2,000 yr: 114 m wide at 0.05 m, 65 m at 0.15 m). The Minnesota River record allows up to about 0.2
  of the bank height and does not require it.
- [ ] **10. Several solutions of the width equation over a long step.** Still there (narrowing reinforces itself);
  it no longer stops the runs. Two treatments of its time-stepping made the runs worse.

## After the gravel river

- [ ] **11. The sand river and a confluence** with the same recipe.
- [ ] **12. Fines and overbank deposits** by Wickert et al. (2013), Eq. 31 (reworked fraction against burial
  time; the never-visited share).
- [ ] **13. Older items still waiting:** the MAST-1D comparison; the Debord decision (built as an option, off);
  the confluence weighting in the flow solver (by discharge share, mine, not ruled on); the analyses from before
  2026-11-28 not rerun on the current solver (`check_head_cell.py`, `which_cause.py`, `sweep.py`; NOTE Sect. 5 to
  7); and the earlier list awaiting AW in `FRAME.md` (Ferguson and Church, Rouse base, uniform velocity, supply
  division at a head, 2:1 width bound, D1, D3, width-residual scaling, tolerance).

## Log

(One line per item as it is taken: date, what was decided or done, commit.)

- 2026-11-29, item 1 opened. `analysis-gravel-threshold/flicker_probe.py` (flat floodplain, banks 0.07 yr; 2,000 yr
  in 193 s alone, 299 failed solves): 73 switches of state over 14 cells (2 to 12 a cell), not thousands; the
  "closings met" counted before were retaken steps. From 79 yr a single closed cell travels downstream, cell 2
  to cell 10, each reopening followed within 0.004 to 0.03 yr by the closing of the next; a second pass from
  95 yr. A cell stays closed 0.8 to 1.8 yr (median) and open 4 to 15 yr between passes. At the switches: width
  at its least (4.09 m) while closed; bank stress 0.88 to 1.6 of its threshold; widening and narrowing each 100
  to 1,800 m/yr, narrowing ahead by 300 to 400.
- 2026-11-29, item 1, the seed (AW: "What is the purpose of the seed channel, and what is the purpose of its
  size?"). AW agrees: no bank laws on the seed (his concern: not another binary switch); one parameter for the
  floodplain's relief and the seed's depth, the seed perhaps "one of many, let's say, sinusoidal undulations
  across the floodplain". Not built. `notch_budget_output.txt`: into the notch of closed cell 3 at 80 yr comes
  the whole channel load of the reopened cell above, 0.0644 m3/s (2.5 times the supply), all of it in the
  channel; across the face below leave 0.0192 in the channel and 0.0028 over the floodplain, the face having the
  mean width of the 4-m notch and the 100-m channel below; the surplus is spread over the valley by the
  whole-cell balance; the cell reopens at 81.56 yr when the arriving load has fallen to 0.033.
- 2026-11-29, item 1, AW's rules for a channel that reforms. (a) "When is it important to have a channel and when
  is it not? If the entire system is aggrading ... having a channel is not necessary ... if a channel is
  incising, then it is intrinsically necessary." (b) Downcutting is "overall more sediment moving out of a cell
  than there is moving into a cell"; then a channel "will come into existence if it is capable to do so", that
  is, if it can have a geometry with the stress on its banks equal to their strength: gravel, (1 + epsilon)
  tau*_c; sand, (1 + epsilon) tau_beta,crit. If not, no channel forms. (c) Its width: "let's use the widening
  equals narrowing definition", with iteration if needed (this keeps the ruling of 2026-11-27 that the dynamic
  model's width is its own; the closure's threshold channel is the test of existence only). (d) On my remark
  that a newborn channel narrows at once: "I'm really not so sure ... it will also start to deepen at once,
  which should increase stress on the banks." Accepted: a channel that cuts down takes water back from the
  floodplain, which the width law alone does not see. (e) To consider: the widening and narrowing laws recast as
  a relaxation in time towards the width at which they balance.
  Trials: `closed_width_*.txt` (closed cells at the closure's threshold width, no bank laws; bank still at the
  roughness height; reopening test unchanged): flat floodplain 112 yr in 286 s against 114 yr without, and 1,096
  retaken steps against 200: no gain. `width_relaxation_output.txt` (one cell, bankfull normal flow, fixed
  slope): the law has one equilibrium there, 93.037 m; backward Euler over 1 yr from 150 m gives 97.9 m where
  the law integrated finely gives 120.9 m, and over 10 yr from 250 m it has three roots (94.4, 188.7, 221.7 m;
  fine integration 230.9 m); the relaxation b_eq + (b0 - b_eq) exp(-dt G(b0) / (b_eq - b0)) gives 134.2 m and
  234.9 m, one answer always.
- 2026-11-29, item 1, AW: two reasons for which no channel forms. Too wide: the channel with its banks at their
  strength would be as wide as the valley ("it's just all floodplain still"; an existing channel under
  wall-to-wall flow persists until it is erased). Too narrow: "no stable channel that can hold exactly its
  critical stress on its banks ... so impossibly narrow that the hydraulic radius would not allow it."
  `analysis-gravel-threshold/too_narrow_output.txt` (gravel, 30 mm, with the hydraulic radius): a rectangle's
  hydraulic radius is largest at twice as wide as deep, so a threshold channel needs Q >= 8 K S**0.5 R***(8/3),
  R* = (1 + epsilon) tau*_c R D / S; this least discharge goes as S**(-13/6). At S = 0.005: 4.54 m3/s. For
  Q = 100 m3/s: none below S = 0.00120 (too narrow), none above S = 0.01927 (as wide as the 500 m valley).
- 2026-11-29, item 1 and item 10, the width as a relaxation (AW: "it turns two competing values, which could
  become arbitrarily large, into a single bounded exponentially decaying approach to a stable equilibrium").
  Note: `note-width-relaxation/width-relaxation.pdf`. In the solver as a trial, off (`_width_relaxed`,
  `_width_relaxation`); the width routines now ask the section for the width's rate alone (`only_width`), which
  also speeds the default (suite 65 s). Runs through `evolve`, banks 0.07 yr, six together, 280 s
  (`width_relaxed*_s*.txt`): relief 0.3 m, 2,000 yr in 179 s (8 retaken steps; it failed within 18 yr before);
  0.2 m, 2,000 yr in 218 s (22; before 1,137 to 1,277 yr with 244 to 302); 0.03 m, 100 yr; no relief, 105 yr with
  630 parts against 116 yr with 1,124 parts by the root. Two together, no relief, 320 s
  (`width_relaxed*_pair_*`): relaxation 114 yr, root 173 yr.
  Where the two unfinished runs spend their time (`stuck_probe_s0.txt`, `stuck_probe_s0.03.txt`; relaxation; two
  together): no relief: 149 of the first 270 s in 65 to 95 yr (31 switches of state, 137 failed solves) and 16 s
  in 160 to 165 yr; otherwise one part a year at about 0.05 s; 240 yr reached in 270 s. In the slow stretch
  cells 0 to 5 are open with banks 0.04 to 0.2 m above the seed's, 0.6 to 0.97 of their water over the
  floodplain, and widths that alternate from cell to cell between the least (4.09 m) and 35 to 55 m; the failed
  solves have their largest residual in the energy row and many end at the limit of 50 iterations with
  residuals of 1e-4 to 1e-3 m. Relief 0.03 m: the same, in 65 to 70, 75 to 80 and 85 to 90 yr.
  AW, of the pulses of closing and reopening that travel down the reach: "These are the exact pulses and styles
  of propagating instabilities or just irregularities that we would like to remove."
- 2026-11-29, item 1, the water surface over the alternating cells (AW: "tell me what the water surface elevation
  is doing at these locations"). `water_surface_probe_output.txt`, `froude_probe_output.txt` (no cross-valley
  relief, 70 yr): the water surface is parallel to the valley floor to within 1 % in cells 1 to 3 (slopes 0.0110
  to 0.0113) and does not alternate; sheet 0.16 to 0.17 m over the floodplain, 0.41 to 0.44 m in the channels.
  Channel Froude number 0.90 to 0.97 in cells 1 to 4 (floodplain 0.76 to 0.83); dE/dh of the section negative in
  seven of the top eight cells (-0.06 to -0.44). Normal flow 0.40 m deep on this gravel reaches Fr = 1 at a slope
  of 0.01219. The solver issued no warning. **My reading that this near-critical flow is what makes the solves
  fail was tested and is refuted** (`stuck_probe_s0_vh0.txt`, `_vh0.5`, `stuck_probe_s0.03_vh0.txt`; trial
  `_velocity_head_factor`): with no velocity head in the energy equation the run without relief reaches 107 yr in
  290 s with 224 failed solves, 176 of them still in the energy row (with the velocity head: 2,000 yr in 246 s);
  with half of it, 106 yr. What the sampled failed solve shows instead (`stuck_scan_s0.txt`; 70.5 yr): the
  residual rises along Newton's step from the first 1e-8 of it, smoothly; the solver's Jacobian differs from
  central differences by 72.8 against a largest entry of 307.5 in the energy row and by 2.36 against 15.5 in the
  whole-cell row, both at cell 4, whose channel is 4.20 m wide (its least: 4.09 m); and a step built from the
  differenced Jacobian does not lower the residual either. The residual has a corner at that state: the least
  width.
  Relief and the Froude number, one section (cell 2 at 70 yr, depth 0.41 m): channel Froude number 0.96, 0.94,
  0.91, 0.77 and dE/dh -0.22, -0.17, -0.06, +0.26 at reliefs of 0, 0.05, 0.1, 0.2 m.
- 2026-11-29, AW's rulings on the audit (`AUDIT-decisions-vs-code.md`), to build, none built yet:
  (a) The width relaxation and the reforming channel "should be on by default." Tried: six tests fail (by the
  relaxation: arrival-rule Jacobian [returning]; bed-material conservation [1.0-0.01-0.5]; self-formed solver
  [0.5], 37 iterations against a limit of 15; width relaxes at the widening time, 0.9117 against 0.9231. By the
  reforming trial: the guard against calling the closure's equilibrium relation; the filling test that expects
  the seed). Filling runs, banks 0.07 yr (`reform*_relaxed*_s*.txt`, `default_check_*.txt`): relaxation alone,
  relief 0.1 m: 2,000 yr in 100 s (root: 82 s). With the reforming trial: 0.03 m 1,873 yr in 270 s (100 yr
  before); 0.05 m 2,000 yr in 201 s; 0.2 m 1,846 yr in 270 s; 0.1 m 133 yr in 272 s; none, 113 yr in 270 s.
  Defaults left off until the tests are settled and 0.1 m is understood.
  (b) Audit 2: "When a channel is valley-wide, it becomes the floodplain with no channel. An inset channel can
  form later through the reforming equilibrium."
  (c) Audit 3 and 4: "we should entirely remove the seed channel ... scour this out of everything. There is no
  seed channel. It's okay to not have a channel."
  (d) Audit 5: the mean width at a face stays; "we have to make sure everything else is continuous too, including
  sediment concentration, sediment and transport, flow". Measured (`face_continuity_probe_output.txt`, 70 yr, top
  10 faces): the face's value lies between its two cells' at 10 faces for width, bank height and water surface,
  9 for depth, floodplain share and floodplain load, 5 for the channel's concentration, 2 for the channel's load.
  (e) Audit 9: the newborn channel gets "whatever fraction of the discharge goes through the new channel";
  iterative; erosion of the floodplain builds a channel of equilibrium geometry with the area of what was
  eroded, which takes flow and erodes further: a positive feedback that is real.
- 2026-11-29, **the seed removed; channels erased and formed** (AW: "remove the seed entirely ... a valley-wide
  channel will also become a floodplain, and your [newborn] channel will have only its share of the flow ...
  necessary to do together"). In the solver, default, no switch: `seed_height` and `seed_aspect` are gone from
  the constructor and the seed from the bank laws; a cell with no channel is one surface (`z_t = z_f`), its
  width a label. `_march` erases a channel between parts where its bank is below 0.1 mm, where it is as wide as
  0.99 of its valley (the old refusal is gone), or where it is as narrow as twice its bank height (**mine, for
  AW:** his too-narrow rule applied to a channel that exists); thalweg and floodplain go to their mean. It forms
  one where a cell with none had more leaving than arriving and a floodplain balance that would deepen a channel:
  `_nucleus`, the smallest channel that does not heal, found with the channel's own share of the water by
  conveyance (scan of bank heights from 0.01 to 30 times the sheet's depth, 36 values; widths from twice the bank
  height to 0.99 of the valley, 120 values: both grids mine). `nucleus_probe_output.txt`, 0.07-yr banks, one
  section: at a floor slope of 0.011 the smallest channel is 0.25 m deep and up to 12.4 m wide with 0.10 of the
  water; at 0.005, 0.45 m and 8.9 m. Below that size narrowing, which goes as one over the bank height, wins at
  every width. Tests (278 pass): the filling test rewritten for an erased channel; the forming channel is the
  smallest that holds; forming and erasing conserve bed material; each shown to fail with its mechanism broken.
  **Filling runs, banks 0.07 yr, width relaxed, six together** (`noseed_relaxed*_s*.txt`): relief 0.2 m,
  2,000 yr in 193 s (3 erased, 3 formed); 0.1 m, 105 yr in 276 s (5, 5); 0.03 m, 56 yr in 271 s (12, 12); none,
  58 yr in 280 s (15, 15). With the seed and the relaxation: 0.1 m 2,000 yr in 100 s, none 2,000 yr in 246 s. So
  three of four are slower than with the seed. Lead (0.1 m alone, profile): 131 solves for 102 parts with 74
  residual evaluations each, and the forming routine negligible: the solves are hard, not the switching. Every
  erased channel was formed again. Not diagnosed.
  The older scripts of `analysis-gravel-threshold` that set `seed_height` or `_seed_height` no longer run as
  written (their outputs stand as records of the model with a seed). `NOTE-filling-channel.md` describes the seed.
- 2026-11-29, flow or morphodynamics? (AW). `flow_or_morpho_probe.py`, `flow_or_morpho_s0.1.txt`, `_s0.txt` (no
  seed, width relaxed, two runs together, 240 s). Relief 0.1 m: 245 solves converged (median 5 iterations), 115
  failed, 87 with the largest residual in the energy row and 28 in the whole-cell row. No relief: 217 and 124 (93
  energy, 31 whole cell). For the first 30 failures of each run the flow was solved alone, bed and widths held:
  it converged in 30 of 30 on the bed at the start of the part and in 30 of 30 on the bed of the failed iterate,
  in 0 to 5 iterations. No failed part was shorter than 1e-3 yr (smallest 9.4e-2 yr and 3.3e-3 yr). Both runs
  fail first in the first year (parts of 1 yr down to 0.03 yr), at cells 0 and 1.
- 2026-11-29, the head in the first years (`head_first_year_s0.txt`, `_s0.1.txt`; AW: is there a channel when the
  runs first fail?). There is: all cells have channels, none erased or formed in three years. No relief: the head
  channel's bank falls from 0.628 m to 0.146 m in 0.055 yr and to 0.040 m by 0.117 yr; the solves of 1 yr down to
  0.0156 yr fail (seven) and the one of 0.0078 yr converges; afterwards parts of 0.5 yr converge in 2 to 5
  iterations with the head at a bank of 0.04 to 0.07 m, 0.77 to 0.90 of its water over the floodplain, and a
  channel load of 0.00 to 0.01 of the supply. Relief 0.1 m: four failed solves, then the same with a bank of
  0.14 m. Found on the way: a last part cut short by the end of a step shortened the next step's first part
  (0.0078 yr, then doubling again, every year). Fixed in `_march`; two runs together, 240 s
  (`noseed_stepfix_s*.txt`): 0.1 m 129 yr (102 before), none 75 yr (58 before). The filling test's budget
  tolerance for a one-part step is now the solver's tolerance over the valley's area (it was a relative 1e-7,
  tighter than the solve).
- 2026-11-29, one step through the collapse of a channel (AW: "Is there a way to smoothly numerically integrate
  through filling the channel and moving on to the floodplain?"). First step after the supply doubles, no relief.
  (1) `fill_through_probe_output.txt`: the cell forecast to fill solved as one surface for the whole step:
  converged for 5 yr (7 iterations), failed for 1 yr and 25 yr; and in each the floodplain balance of that cell
  is negative (it would cut a channel). In the reference the head does not fill: its bank falls to 0.04 m in
  0.1 yr and stays (0.041 m at 1 yr, 0.249 m at 5 yr, 0.241 m at 25 yr).
  (2) `step_continuation_probe_output.txt`: every channel kept, and the step of length T solved from the
  starting state by continuation in its length (a shorter length's solution is the first guess of the next
  longer, all from the same starting state): T = 1, 5 and 25 yr all reached, in 11, 9 and 22 solves against 8,
  13 and 34 parts of the solver's stepping; lengths past about 0.3 yr take 3 to 8 iterations each; four or five
  of the solves of each are the failed tries on the way down to a length that converges (0.004 to 0.02 yr).
  Not in the solver yet.
- 2026-11-29, what holds the head's 4-cm channel (AW: "Were you able to form it and maintain it based simply on
  sediment transport moving from the channel to the floodplain?"). No. `head_shallow_channel_probe_output.txt`,
  1 yr: exchange from channel to floodplain over the cell 0.000003 m3/s of a supply of 0.02528. The supply is
  divided at the head as the head section divides its own transport: 0.01323 to the channel (86.67 m wide),
  0.01204 to the floodplain; the channel passes 0.01073 through the face below, the floodplain 0.00000; thalweg
  and floodplain then rise at 1.4060 and 1.4073 m/yr. Shields stress 0.660 (channel) and 0.549 (floodplain) of
  critical: both on the taper's tail; the cell's own loads are 0.000033 and 0.000030 m3/s.
  AW asks for a forecast of the channel's shape at the end of a step; proposal given to him the same day (not
  built): mean elevation and slopes from the one-surface model's implicit step; on those, each cell's bank
  height and width relaxed exponentially from their present values to their balance (bank: thalweg and
  floodplain rising alike; width: widening = narrowing); that state as Newton's first guess.
- 2026-11-29, AW: "I suggest that the faces hold the mean of the sediment transport capacity in both the channel
  and overbank regions of those above and below", in place of the capacity of the mean geometry. Measured before
  building (`face_mean_capacity_probe_output.txt`; both at the face's energy slope): head face at 1 yr, channel
  load 0.01073 by the mean geometry, 0.01355 by the mean of the capacities, 0.00003 by the cell above alone; at
  30 yr, cells 0 to 3 with widths 32.8, 9.4, 22.7, 27.9 m, the two differ by 0.3 to 3 % at faces 0 to 3
  (0.02091 against 0.02034; 0.01661 against 0.01666; 0.01373 against 0.01408; 0.01242 against 0.01222), while
  the cell above alone gives 0.03090, 0.00961, 0.00984, 0.00307. Not built; reported to AW.
- 2026-11-29, **a second rule for dividing bed material inside a cell** (AW: "provide a channel plus floodplain
  combined sediment load as input to each cell, and have that cell itself partition it based on channel and
  floodplain sediment transport capacities ... the individual cell would partition morphological evolution, and
  the faces would provide the fluxes"; as an option beside the Rouse rule, "You can switch one or the other").
  Built: `sediment_partition="capacity"` on the solver (name mine), default `"rouse"` (unchanged). The
  floodplain's balance is its rise plus the cell's net export times the floodplain's share of the cell's own
  transport, over the floodplain's area; a head's supply is part of what arrives, with no rule of its own. Tests
  in `tests/test_capacity_partition.py` (282 pass). Filling runs, banks 0.07 yr, width relaxed, no seed, six
  together, 270 s (`partition_*_s*.txt`):
  no relief: capacity 2,000 yr in 171 s, 12 parts beyond one a year, 2 channels erased, none formed, the two
  head cells without a channel at the end; rouse 74 yr in 275 s, 145 parts beyond, 20 erased, 16 formed.
  0.03 m: capacity 2,000 yr in 242 s, 14 beyond, 3 erased, 1 formed; rouse 54 yr in 270 s.
  0.1 m: capacity 15 yr in 298 s, 148 beyond, none erased or formed; rouse 126 yr in 280 s. Not diagnosed.
  Not yet checked for the capacity rule: the bed-material budget over a whole run; the end state against anything
  independent.
  AW, same turn: "In both of these cases, each cell may simply receive a total load from above, and then may use
  its internal rule to partition it." The Rouse option is not yet of that form: it still keeps the two loads
  apart across a face. What its rule inside a cell would be needs his word.
- 2026-11-29, AW: "Let's hold, but deprecate the [Rouse] approach for the moment." Done: `sediment_partition`
  now defaults to `"capacity"`; `"rouse"` stays in the code, marked held and deprecated in the docstring;
  `tests/test_arrival_rule.py` names the Rouse rule so that it stays tested. 282 pass. The filling runs of the
  new default are those of the entry above.
  AW: "How does the floodplain relief affect the floodplain sediment transport capacity?" One section (Q 100
  m3/s, valley 500 m, slope 0.005, channel 93 m, depth solved; computed in the session, not saved as a file):
  floodplain's share of the section's load at a bank of 0.10 m: 0.1134 with no relief, 0.1384 at 0.03 m, 0.3994
  at 0.1 m, 0.8599 at 0.2 m; at a bank of 0.30 m: 0.0003, 0.0004, 0.0027, 0.0325; at 0.63 m: 0 in all.
- 2026-11-29, the capacity rule with 0.1 m of relief: slow or failed? (AW). Slow: no solve was accepted
  unconverged. `head_capacity_s0.1.txt` (150 s, alone, to 12.8 yr): failed solves by year: 4 in year 0, none in
  years 1 to 7 (one solve a year, 3 iterations), then 23, 23, 20, 21 in years 8, 10, 11, 12. The head channel
  does not fill: bank 0.043 to 0.049 m through year 8, with 0.78 to 0.93 of the water over the floodplain, while
  its width falls from 85.65 m (1 yr) to 24.55 m (8 yr) and 8.93 m (8.69 yr); the failures begin there. After
  that the width goes back and forth (47.69 m at 9 yr, 22.00 at 10, 28.31 at 11, 25.06 at 12), and at 12.34 yr
  the head's bank is 0.205 m with the bank of cell 1 down to 0.139 m, back to 0.081 and 0.375 m by 12.43 yr.
  With no relief under the same rule the two head cells end without a channel.
- 2026-11-29, a channel that is floodplain-like is none (AW: "when the channel becomes simply floodplain-like,
  then it ceases to be a channel ... a consistent rule that works whether or not we have any floodplain
  topography"). Built, default: a channel is erased where its bank is no higher than the relief `s` (elevations
  spread from `-s` to `+s` about the bank top, so at a bank of `s` the channel's bed is level with the
  floodplain's lowest ground), and none forms that shallow. **The threshold `H <= s` is mine, for AW.** With no
  relief it is the rule as before. 282 pass; no test of its own yet. Filling runs, capacity rule, banks 0.07 yr,
  width relaxed, six together, 270 s (`relief_erase_capacity_s*.txt`): none: 2,000 yr in 176 s; 0.03 m:
  1,348 yr (5 erased, 2 formed); 0.05 m: 47 yr (13, 10); 0.1 m: 1,959 yr (1, 0) against 15 yr before the rule;
  0.2 m: 53 yr (23, 2; 21 cells without a channel); 0.3 m: 55 yr (21, 2; 19 without). The starting channel's
  bank is 0.63 m. `relief_erase_rouse_s*.txt` are the same six with the Rouse rule (the script's default then).
- 2026-11-29, **the switch replaced by a blend** (AW: binary switches are "incompatible with our solution method
  ... what we need is a rule that allows the channel to gradually blend into the floodplain"; he chose "the
  depth at which the channel and corrugated floodplain carry the same load per unit width as the point to which
  the channel vanishes", the floodplain's mean for now and not its deep points). Built, default, the relief
  switch of the entry above removed: (1) the bank in the bank laws is the mean height of the floodplain above
  the bed, `H_b = [max(H + s, 0)**2 - max(H - s, 0)**2] / (4 s)`; (2) widening and narrowing are both multiplied
  by `chi = clip(1 - q_f / q_c, 0, 1)`, `q_f` the floodplain's load per unit of its width and `q_c` the
  channel's. The relief's quadrature is now one call. Tests: `tests/test_channel_blend.py` (284 pass), each
  shown to fail without its part of the blend.
  **Filling runs, capacity rule, six together, 270 s (`blend_capacity_s*.txt`): no relief 2,000 yr in 192 s (29
  parts beyond one a year); with relief all slow: 0.03 m 34 yr; 0.05 m 17 yr; 0.1 m 28 yr; 0.2 m 24 yr; 0.3 m
  53 yr; 64 to 91 parts beyond one a year in each.** With the switch: 0.03 m 1,348 yr, 0.1 m 1,959 yr. Head bank
  heights at the end of the blended runs: 1.717 m (0.03), 2.892 m (0.05), 0.439 m (0.1). Not diagnosed.
- 2026-11-29, the channel removed at the point of equal load (AW: "we chose the equal load point specifically
  because this is the smooth point at which to remove the channel ... Leaving it in place means that we have a
  fundamentally unstable channel in the landscape. The way to return it would be to recreate the channel as this
  near threshold feature"). My build of the entry above had only frozen the banks there and left the channel;
  my wording to AW had hidden that. Built now, default: a channel is erased where `chi < _chi_gone` (0.01: mine;
  chi reaches zero only in the limit), and the forming channel must have `chi >= 2 _chi_gone`. Test added and
  shown to fail without the removal (285 pass). Filling runs, capacity rule, six together, 270 s
  (`gone_capacity_s*.txt`): relief 0.1 m: 2,000 yr in 240 s (1 erased, none formed). **No relief: 64 yr in 284 s,
  10 erased, 9 formed, head bank 3.072 m** (before this change: 2,000 yr in 192 s, 1 erased, none formed).
  0.03 m 36 yr; 0.05 m 46 yr; 0.2 m 27 yr; 0.3 m 54 yr. Not diagnosed. With no relief, chi below 0.01 means a
  bank below about a thousandth of the depth, so the removal comes at nearly the same bank as before; what
  differs in this run is that channels form again (9), which the earlier run never did.
  AW, same turn: set the corrugated floodplain aside for now, "have only a flat floodplain ... for our early
  tests. The corrugated floodplain can return later." `_floodplain_relief` stays in the code, off, as it was.
- 2026-11-29, AW: "Please reverse my decision to blend the channel into the floodplain. Keep the blend versus not
  blend question available as an option." Done: `channel_blend` on the solver, default `False`; with `True` the
  blend of the two entries above (bank seen, chi on the bank laws, removal at chi < 0.01). 286 pass. **Flat
  floodplain, capacity rule, banks 0.07 yr, five runs together, 270 s (`flat_blend*_relaxed*_*.txt`):**
  blend off, width relaxed: 2,000 yr in 239 s and, repeated, in 232 s; 2,012 parts (12 beyond one a year); 2
  channels erased, none formed; the two head cells without a channel at the end.
  blend off, width by its root: 2,000 yr in 184 s; 2,013 parts; 2 erased, none formed.
  blend on, width relaxed: 68 yr in 293 s; 153 parts beyond one a year; 11 erased, 10 formed.
  blend on, width by its root: 75 yr in 275 s; 397 beyond; 56 erased, 55 formed.
  (The "steps accepted unconverged 31750" of the root run's file counted NumPy's divide warnings in cells
  without a channel, 1,957 in 60 yr and all of that kind; the script now counts the solver's own warning only.)
- 2026-11-29, AW: the blend and the floodplain's relief go "in this pile of things to manage later. Right now,
  let's see how the code runs just by itself with the blend off ... I'm ready for a working code." And, to keep:
  "This edge and this discrete definition of channel versus floodplain is something that we need to find a way
  to actually truly blend, rather than simply finding better and better patches for. But that can come later."
  **Checks of the default code** (no seed, capacity rule, no blend, flat floodplain;
  `analysis-working-code/check_run.py`, `check_run_A.txt`, `check_run_B.txt`; gravel river, supply doubled,
  2,000 yr):
  Case A (Xi = 1, banks 1e-6 yr, Wong and Parker's sharp law, 80 steps of 25 yr): 80 parts, none unconverged,
  no channel erased; budget over the run closes to 2.38e-12 of the change in storage; against
  FiniteVolumeSolver (same network and steps): head rises 90.408 m (valley mean) against 90.569 m; largest
  difference of valley-mean elevation 0.283 m, at the head.
  Case B (Xi = 0.01, banks 0.07 yr, tapered law, width relaxed, 2,000 steps of 1 yr): 2,012 parts, none
  unconverged, 2 channels erased, none formed, cells 0 and 1 without a channel at the end, 178 s; budget closes
  to 2.34e-08 of the change in storage (5.65e-07 m over the valley floor). **No valid comparison with the base
  model for case B yet:** the script ran the base model on the network's own supply, not on the dynamic
  model's 0.025277 m3/s, so the 11 to 17 m it prints is a difference of supplies, not of models.
- 2026-11-29, AW: move forward "in a semi-automated way": the width relaxation the default; a matched-supply
  comparison as a test; tests of filling rivers; unit tests and known comparisons with GRLP; docstrings and
  notes; messy is accepted until the sand river runs, then a tightening. Done:
  (1) **Width relaxation the default** (ee479ed). Found on the way: its balance width was known to 1e-7 only
  (the Jacobian noisy; the filling test hung with instant banks): now to rounding, by bisection where the
  secant stalls at a sharp bank threshold; a tolerance of 1e-13 still failed five tests. One exponential over a
  long step lagged a narrowing channel (supply halved, 250-yr step: 94.56 m against 58.63 m by 1-yr steps; the
  backward-Euler root 62.26 m): now in 16 parts of the step (59.17 m). Cost: suite 270 to 306 s (65 s before).
  Accuracy for a slowly adjusting width at a step of T_w / 12: rate 1.1085 of the law's (root: 0.9654); both go
  to 1 as the step shrinks. At fixed depth against the law integrated finely (`tests/test_width_relaxation.py`):
  median error 0.2 % of the change over 0.05 yr, worst cell 5.8 % (a channel just starting to narrow). A trial
  of the note's exact form (time-to-width integral on nodes) was no better at 24 to 96 nodes and is not in the
  code (saved in the session's scratchpad only).
  (2) **Matched supply** (`analysis-working-code/matched_supply.py`, `_output.txt`): with 0.025277 m3/s in both,
  the realistic case differs from the base model by 3.9 m (25 yr), 5.0 (50), 5.3 (100), 15.7 m (200 yr); head rise
  37.850 m against 53.461 m at 200 yr. Not an error by my reading: at banks of 0.07 yr the dynamic channel is
  narrower than the closure's and carries more (its initial load 0.012639 against the closure's 0.008475 m3/s).
  The base model is a target only for full exchange and instant banks; that comparison, at one supply for both,
  is `tests/test_dynamic_runs.py` (0.283 m over 90 m of rise).
  (3) **Filling river test** (same file): 12 yr, head channel erased in year 1, one part a year after, budget
  closed, none formed; the head's rise of 12.0242 m kept as a record.
  (4) Docstrings of the solver rewritten; status header on the audit; state section at the top of `FRAME.md`.
  293 tests pass in 297 s.
- 2026-11-29, runtime and **the sand-bed river** (AW: "Continue with the sand-bed case"; checklist item 11, its
  first half). `analysis-working-code/run_river.py` and `run_*.txt`.
  Runtime, gravel filling case alone (101 cells, steps of 1 yr, `run_gravel.txt`): 2.44 model yr per wall second
  over the first 200 yr, 7.05 over 1,692 yr (240 s); from 1,000 yr on about 0.06 s a step.
  Sand river (D 0.5 mm, n 0.035, Q 12,000 m3/s, valley 20 km, slope 1.5e-4, 101 cells of 2 km), defaults, no
  change to the solver needed. Supply doubled, 2,000 steps of 1 yr, four runs together: Xi 0.1 and banks 0.07 yr:
  2,000 parts, none unconverged, no channel erased, 28.45 yr/s, budget 1.5e-06; Xi 0.01, 0.07 yr: 18.73 yr/s,
  1.4e-09; Xi 0.1, 1 yr: 2,001 parts, 27.79 yr/s; Xi 1, 1e-6 yr: 31.18 yr/s. Supply halved (Xi 0.1, 0.07 yr):
  2,000 parts, banks to 12.3 m, 31.81 yr/s. Supply five times: Xi 0.1: channels widen to their valley and 11 are
  erased by 1,680 yr, none formed, none unconverged, 11.19 yr/s; Xi 0.01: 295 parts for 203 steps, 1.26 yr/s
  (slow, converging; not looked into). Against the base model with full exchange and instant banks, 20 steps of
  100 yr: floodplain within 0.0747 m (supply x2, head +25.240 m) and 0.0118 m (x0.5, -11.862 m).
  Tests added to `tests/test_dynamic_runs.py`: the two comparisons; doubled supply a step at a time (head rise
  5.3827 m as a record); a channel that widens to its valley is erased (shown to fail with that erasure off).
  Not done for sand: a confluence (the second half of item 11); fines and overbank deposits (item 12).
- 2026-11-30, **confluences in the dynamic solver** (AW: "one of the core purposes"; checklist item 11, second
  half, and the "confluence weighting" of item 13). `analysis-confluence/`. The solver already ran a confluence;
  what was wrong was at the junction: the face below a tributary took the mean of the tributary's widths and the
  whole trunk cell's, so at a steady state of the base model the junction nodes drifted (last tributary node
  1,214.8 to 1,360.9 m, bank 4.895 to 4.441 m; `first_look_grlp_x1.txt`). Changed (**mine, for AW**): that face
  takes the trunk cell's channel and valley widths by the tributary's share of the discharge arriving there
  (`_q_share`; 1 where one node stands above; the bank height's mean is unchanged). Then the steady state holds
  exactly (`shared_grlp_x1.txt`: floodplain less base 0.0000 m, loads 0.28862 + 0.28862 = 0.57725), and with the
  supply doubled the floodplain is within 0.0809 m of the base model after 1,000 yr (0.1404 m before).
  Tests, `tests/test_dynamic_confluence.py` (301 pass): steady state for equal (6,000 + 6,000) and unequal
  (8,000 + 4,000 m3/s) tributaries; doubled supply against the base model, budget with two heads; Jacobian at the
  junction by central differences; shown to fail without the share in the faces, and without it in the Jacobian.
  Runs at realistic banks, four together (`confluence_*_x*.txt`), none with an unconverged solve, the two
  tributaries alike to 1e-11 m: gravel, supply x2, 500 yr: 514 parts, the two head channels erased, none formed,
  6.18 yr/s; gravel x0.5: 500 parts, 24.34 yr/s; sand x2, 2,000 yr: 2,000 parts, 39.69 yr/s; sand x5, 400 steps
  of 5 yr: 414 parts, 18 channels erased, 40.22 yr/s. Budget error over throughput 5e-7 at most.
  Not tested: three or more tributaries at one node; tributaries of unlike slope or grain size; a tributary
  with no channel at the junction (the cases above erase at heads only).
- 2026-11-30, AW on the junction rule: "I agree with your trunk [stream] proportionality." And: a tributary
  network is a binary directed graph, so junctions of three or more wait; a one-to-one join of two rivers is to
  be tested. Done: one river as a single segment against the same river as two segments in series (split after
  node 29 and after node 2), dynamic solver at realistic banks: sand with supply x2 (20 steps of 5 yr) and x5
  (12 steps, a channel erased), gravel x2 (15 yr, the head channel erased): floodplain, thalweg, width and depth
  identical (difference 0.00e+00), same parts, same erasures; the base model likewise. Test:
  `test_two_segments_in_series_are_the_river_they_make` (three cases; it also shows that a junction stretched by
  half a cell does change the answer, so the comparison is not blind to the junction). 304 tests.
- 2026-11-30, **a tributary with no channel where it meets the trunk** (AW: "Now try the channel[-less]
  tributary"). `analysis-confluence/channelless_tributary.py`, `channelless_*.txt`: the channels of tributary 1
  taken away by hand over its last 3 cells or all 31, the twin and the trunk keeping theirs.
  Found: with all 31 gone the sand run hung in its second step. Nineteen channels formed at once, each given the
  depth of the scan (normal flow at the cell's friction slope), which put their water surface 0.4 m below the
  uncut cells downstream; the energy line then rose downstream, the first trial state was refused, and the
  step control halved without end. Fixed: the water surface is kept when a channel is cut; and a state that is
  refused at every length of step now raises an error where it looped.
  After the fix, none with an unconverged solve, budget error over throughput 4e-8 at most:
  sand, steady supply, 3 cells: 3 channels formed; at 1,000 yr the tributary is its twin at the junction (bank
  4.927 against 4.928 m, width 1,201.7 against 1,201.5 m). Sand, steady, 31 cells: 31 formed by 200 yr; 4.925
  against 4.928 m and 1,202.3 against 1,201.5 m at 1,000 yr. Sand, supply halved: 31 formed. **Sand, supply
  doubled: 26 formed, and 5 cells stay without a channel to 1,000 yr, while the twin, which began with channels,
  keeps all of its own**: two states under one forcing. Gravel, steady, 31 cells: 30 formed by 60 yr, one cell
  still without at 300 yr; gravel, 3 cells: 3 formed; gravel, doubled: 30 formed, 1 erased.
  Tests: `test_a_tributary_with_no_channel_at_the_junction_cuts_one_again` (3 cells; all 31, shown to fail
  with the water surface not kept).
- 2026-11-30, **the flow solved alone after an edit** (AW: "If the flow-only solve is cheap, then I agree that it
  does seem worth to add"; and keep the simple first guess available too). Built: `_energy_rows` (the energy
  block at fixed bed and widths, defined whatever the sign of the energy slope), `_flow_only` (Newton on the
  depths), called from `_march` after channels are cut and after they are erased (`_flow_after_edit`, default
  True; False keeps only the water surface, which is also the fallback where the flow-only solve does not
  converge). Its residual is the full system's energy block exactly (difference 0.00e+00); its Jacobian agrees
  with central differences to 3.8e-04. Sand, whole tributary channel-less, 200 yr: 43 parts with it (6 flow
  solves) against 46 without; the two end within 5.65e-03 m in the floodplain and 0.885 m in width (of about
  1,200 m). Gravel filling river, 12 yr: the same to 1e-11. Tests: `tests/test_flow_after_edit.py`, shown to
  fail when the solved depths are thrown away. 308 pass.
  **A first look at backwaters** (AW: "making sure that we're not at the edge of a cliff"),
  `analysis-working-code/backwater_look.py`, `backwater_*.txt`: the water level at base level held above the
  valley floor there, supply steady. Gravel, 1 m and 3 m above (bankfull depth 0.628 m): 155 and 149 yr in 150 s,
  248 and 224 parts, none unconverged. **Sand, 3 m and 8 m above (bankfull 4.912 m): the first two steps of 5 yr
  converge in 10 and 11 iterations, then the run stalls: every solve fails down to parts of 1e-5 yr, with the
  largest residual in the energy row of node 86 (of 101), in the backwater.** Failures that persist as the part
  goes to zero are failures of the flow (or of a width that answers at once), by the test of 2026-11-29. Not
  diagnosed. An older note of the same kind: `ENHANCEMENT-channel-floodplain-interaction.md`, "Not done".
- 2026-11-30, the sand backwater's stall, looked into (AW: "I can't intuit, though, why they're running slowly
  here"). `analysis-working-code/backwater_stall_probe.py`, `_output.txt` (water level 3 m above the valley
  floor at base level, Xi 0.1, banks 0.07 yr). At 10 yr parts of 0.01 and 1 yr converge (2 and 5 iterations)
  and 5 yr fails. Taken on in steps of 0.25 yr, the run sticks in the step after 11.25 yr: ten halvings fail
  (down to 2.4e-4 yr), a part of 1e-4 yr converges in 1 iteration. **So my line of the entry before, that
  failures persisting to tiny parts are the flow's, was wrong here: the flow is benign (Froude 0.08 to 0.22,
  dE/dh +0.92 to +0.99 at 10 yr) and parts of 1e-4 yr go through.** State at the sticking point: nodes 74 to 85
  have bank stress 1.00294 to 1.00300 of its threshold, with widening 170 to 173 m/yr against narrowing 187 to
  190 m/yr (net -15 to -17 m/yr); node 86 is at 0.99846 of the threshold and nodes 87 to 96 at 0.957 down to
  0.288, where widening is exactly zero and the channels narrow at 190 down to 16 m/yr; widths have gone from
  about 2,400 m to 1,259 m at node 86 in 11 yr; 0.07 to 0.63 of the water is over the floodplain. Tested: banks
  tapered below their threshold (`bank_taper_exponent` 12, 20, 50; `backwater_sand_rise*_taper*.txt`): still
  no report by 100 yr within 150 s; so the sharp bank threshold alone is not the cause, or the taper as built
  does not remove it. Not diagnosed further.
- 2026-11-30, AW's three candidates for the slow sand backwater (a channel narrowing fast; instabilities; a
  channel closing), against section 5 of `backwater_stall_probe_output.txt` (sticking state, 11.25 yr):
  no channel is near closing (widths 1,259 to 2,338 m against least widths of 4 to 11 m; none erased, no cell
  without a channel); the narrowing is not fast (present width to target at the present rate: 0.017 yr at nodes
  78 to 85, which sit 0.3 m from their targets, then 0.025 yr at node 86 rising to 26 yr at node 94); the
  targets vary smoothly along nodes 78 to 94 (1,796 m down to 144 m) and with depth (0.1 % of depth moves them
  about 0.5 %). What remains is that solves fail: ten halvings in a row down to 2.4e-4 yr. Unexplained: nodes 95
  and 96, next to the outlet, have targets of 2,214 and 2,302 m that do not move with depth, beside 144 m at
  node 94.
- 2026-11-30, **a bug in the width relaxation, found at the discontinuity AW asked to be studied** ("Study this
  [dis]continuity"). Section 6 of `backwater_stall_probe_output.txt`: at nodes 95 and 96 the width law has no
  balance at any width (at the least width, 4 m, the bank stress is still 0.80 of its threshold, because a
  narrower channel sends its water over the floodplain: 0.999 of it), so those channels should narrow to their
  least width; the routine gave them targets of 2,214 and 2,302 m. Cause: the refinement of the root added on
  2026-11-29 (ee479ed) moved the bracket of every cell, also of cells with no root, whose "bound reached" was
  then read from the moved bracket. **Every run since ee479ed had this**: a cell with no balance was held near
  its present width in place of heading for its bound. Fixed (the bound is kept before the refinement); on the
  saved state (`backwater_stall_state.npz`) nodes 95 and 96 now go to 4.01 and 4.83 m.
  **Consequences, not yet worked through:** (1) four tests fail with the fix: the filling river takes one of
  its later years in 2 parts; the tributary without a channel now has channels erased and formed again (3-cell
  case: 1 erased; 31-cell case: 40 formed where 31 were expected), and the flow-after-edit test with it. (2) The
  runs reported on 2026-11-29 and 11-30 after ee479ed (the sand river, the confluences, the tributary without a
  channel, the gravel run's timing) were made with the bug and are to be run again. (3) The sand backwater
  still stalls after the fix (`backwater_fixed_sand_rise*.txt`): accepted parts shorten towards a time near
  11.45 yr (1.25, 0.156, 0.039, 0.0098 yr), each followed by a failed solve with its largest residual in the
  energy row of node 86, the node whose bank stress is crossing its threshold.
- 2026-11-30, after the relaxation's fix (AW: "Do rerun those tests. Consider that both erasing a channel and
  widening a channel to the full width of the valley simplifies the channel and floodplain system into a single
  layer system ... either way, it should behave the same").
  **One layer either way** (bb44a93): the width that a channel-less cell carries is a label and is no longer
  seen at faces: at a face between such a cell and a cell with a channel, the channel keeps its own width and
  the bank height is the mean (one of them zero). Measured: with the head cell's label at 5 m, as left, and at
  490 m, the residual is the same to 0.00e+00 and the runs after 5 yr to 4e-12 m. Test added, shown to fail
  with the label seen again.
  **Forming needs the cutting to have been done** (same commit; AW, 2026-11-29: "the area associated with the
  amount of material that's eroded"): a channel forms only once its cell has cut down without a break by the
  channel's area over the valley's width (`_cut`). Before it, with the fixed relaxation, a cell formed a channel
  that filled within the same 5-yr step and formed it again the next (whole tributary without channels: 71
  formed in 200 yr); with it 42 formed and 15 erased, no cell doing so step after step.
  Tests brought in line (309 pass): the filling river now loses its second cell's channel in year 10 (as the
  runs before ee479ed did) and its record is 13.9720 m; the 31-cell case expects channels in at least 25 cells.
  **Runs again, `analysis-rerun-1130/`** (six together, 240 s or 200 s budgets), none with an unconverged solve:
  gravel filling river: 2,000 yr in 168 s (11.90 yr/s), 2,016 parts, 2 erased, none formed, head +101.634 m.
  sand, supply x2: Xi 0.1: 2,000 parts, head +27.393 m (as before); Xi 0.01: 2,001 parts, +42.135 m (as before);
  Xi 1 instant banks: +25.492 m (as before). Sand x0.5: -11.701 m (as before). Sand x5: 2,000 parts, 13 erased
  (11 before), +110.438 m.
  confluences: gravel x2: 513 parts, the two heads erased; sand x2: 2,000 parts; sand x5: 405 parts, 20 erased
  (18 before); tributaries alike to 1e-11 m.
  gravel backwater, 1 m: 200 yr in 102 s, 247 parts, the outlet cell erased.
  **Worse than reported before:** the whole tributary without channels. Sand: 15 erased and 42 formed in
  1,000 yr, 4 cells without a channel at the end, the junction cell among them, and the tributary's floodplain
  1.04 m below its twin's at the junction (before the fix it matched its twin). Gravel: 4 yr in 258 s, 84
  parts, 8 erased and 38 formed. The three-cell cases are as before. And the sand backwater still stalls.
- 2026-12-01, the sand backwater (AW: "Does it stall once the stress goes below the threshold for bank
  erosion?"). `analysis-working-code/backwater_threshold_history.py`, `_output.txt` (steps of 0.25 yr; corrected
  relaxation; water level 3 m above the floor at base level). No: nodes 77 to 100 all go below their bank
  threshold in the first step (to 0.25 yr), which is taken in one part with no failed solve. They then come
  back above it one at a time from upstream as their channels narrow: 77 and 78 by 0.5 yr, 79 by 0.75, 80 by
  1.5, 81 by 2.0, 82 by 3.0 yr, each in a step of one part with no failed solve. The run sticks (ten failed
  solves) in the step after 3.25 yr, with node 83 at 0.990 of its threshold and rising (0.981 at 3.0 yr); nodes
  84 to 96 at 0.964 down to 0.180. Widths at 3.25 yr: 1,886 m at node 83 against about 2,400 m at the start. What
  sets the seventh return apart from the six before it is not known. (With steps of 5 yr it stuck at 11.25 yr
  with node 86 at 0.998.)
- 2026-12-01, **why the sand backwater sticks** (AW: "Study both what makes the others stable and what makes the
  7th not work"). `analysis-working-code/backwater_return_probe.py`, `backwater_refusal_probe.py` and their
  outputs (steps of 0.25 yr; the step from 2.75 yr, in which node 82 returns to its bank threshold, against the
  step from 3.25 yr, which sticks). **The returns to the threshold are not the cause.** The step that works:
  5 iterations, full Newton steps from the second on. The step that sticks: the largest residual is in the
  whole-cell row of node 94, the solver's Jacobian is right there (mismatch 2e-06 against entries of order 1),
  and every trial state along Newton's step is refused, down to 1e-8 of it, for one reason: flow up the energy
  line below node 99, the face next to the outlet (slope -0.003 of the bed's for the full step). The damping
  falls to 1e-9 and the iteration ends with a residual of 8e-03 m.
  The energy line near the outlet falls in steps that alternate, and the last of them shrinks to nothing: drops
  between successive nodes 94 to 100 [m] at the end of the step that works: 0.0841, 0.0375, 0.0463, 0.0151,
  0.0297, 0.0046 (least energy slope 0.015 of the bed's, at the last face); where the stuck step ends: 0.0983,
  0.0298, 0.0525, 0.0099, 0.0345, 0.0000. Depths there 5.9 to 7.6 m, velocity heads 2 to 9 mm.
  Reading, for AW (not tested): a center's energy equation spans the node above and the node below (the
  centered rule of 2026-11-28), which lets the energy line carry a pattern that alternates from node to node;
  in a backwater the drop per cell is small enough for that pattern to bring one face to zero, and the solver
  refuses any state with a face that does not fall.

- 2026-12-02, **the reading tested: the alternation is the centered form's, in the flow alone** (AW: "how the
  step backwater approach would alter the centered slope decision"). `analysis-working-code/backwater_energy_forms.py`,
  `_output.txt`: the flow alone on the bed and widths at the start of the stuck step (3.25 yr), with the
  solver's centered form (`E[above] - E[below] = S[i] (L_above + L_below)`, in which a node's own energy
  cancels out of its own row) and with the standard step (`E[i] - E[below] = L (S[i] + S[below]) / 2`). Drops of
  the energy line below nodes 94 to 99 [m]: centered 0.0929, 0.0324, 0.0505, 0.0115, 0.0330, 0.0014; standard
  step 0.0953, 0.0519, 0.0364, 0.0267, 0.0198, 0.0151. Depths differ by at most 0.0124 m (node 94) in 4.3 to
  7.6 m. Not done: the standard step in the coupled solve. It was the solver's form until 5045a44 and was taken
  out there because the coupled Jacobian was close to singular with it (`analysis-face-sections/README.md`,
  item 2); the centered form has the opposite blind pattern.
- 2026-12-02, **one row that holds both rules** (AW: "Is there a way for the two to exist together?").
  `analysis-working-code/backwater_energy_blend.py`, `_output.txt`, flow alone on the same bed: the centered row
  (the sum of a cell's two face drops is set by its own friction slope) plus `w` times the difference of the
  standard-step rows of the reach below and the reach above (the difference of its two face drops is the change
  of friction slope across it). Drops below nodes 94 to 99 [m] at the start of the stuck step: `w = 0` (the
  solver) 0.0929, 0.0324, 0.0505, 0.0115, 0.0330, 0.0014; `w = 0.25` 0.0969, 0.0340, 0.0434, 0.0217, 0.0216,
  0.0136; `w = 1` 0.1003, 0.0409, 0.0341, 0.0260, 0.0191, 0.0148; standard step 0.0953, 0.0519, 0.0364, 0.0267,
  0.0198, 0.0151. The form and `w` are mine, for AW. Not done: in the coupled solve; on the run of 2026-11-28
  that broke the standard step; at a confluence and on uneven cells.
- 2026-12-02, **literature on the solver** (AW: "Send Opus agents into the literature to try to find out what
  the best solver should be"). Three reports with source logs in `analysis-solver-literature/`:
  `gvf-numerics.md`, `morphodynamic-codes.md`, `grid-arrangement.md` (each marks what was read, what is
  secondary and what is unverified). Parker's quotations on the upwinding coefficient (Ch. 14 against Ch. 20)
  checked by me against the chapter text. The three agree, as recommendations of the agents: state at cell
  centers; one energy equation per face between adjacent nodes; no even two-point mean at a face without an
  upstream bias. Nothing built from them yet. AW, the same day: "Parker's e-book is a good source and we should
  take it seriously."
- 2026-12-02, **the solver's energy forms and face rules as trial options, and their table** (AW: "Follow all
  of your advice here"). Solver (defaults unchanged): `_energy_form` "centered" | "step" | "blend"
  (`_energy_atoms`; `_energy_blend`, `_friction_weight`, `_friction_weight_head`), `_face_rule` "section" |
  "centers" with `_face_upwind` (the weight of the cell above; "centers" at a weight a_u is Parker's
  upwinding coefficient on the cells' own capacities). Jacobians against central differences:
  `analysis-working-code/solver_forms_jacobian.py` (every variant as close as the default, 1e-4 or better).
  Table: `analysis-energy-forms/forms_matrix.py`, `matrix_output.txt` (11 variants, 6 cases; a run with no line
  did not return from a step in 400 s), `weights_output.txt`, `profile_*.txt`, `breaker_probe.py`.
  Floodplain against the base model's bed, gravel, supply doubled, 20 steps of 100 yr on 1-km cells [m]:
  centered + face section (the default) 0.1494; step + face section 0.0849; step + centers at a_u 0.5 / 0.55
  / 0.6 / 0.65 / 0.75 / 1: 0.0863 / 0.1833 / 0.2799 / 0.3762 / 0.5677 / 1.0403; step with the friction
  weight 0.75: 2.1518; blend + face section 0.1919. Sand, the same measure over the variants that returned: supply x 2, 0.0147 to 0.1239 m (default 0.0747); x 0.5, 0.0102 to 0.0288 m (default 0.0118).
  The sand backwater (5-yr steps to 500 yr; 0.25-yr steps to 20 yr): the default returns from neither; step +
  centers reaches 500 yr at every a_u tried (13 to 40 s, 101 to 103 parts) and 20 yr at 0.5, 0.6, 0.65, 0.75
  and 1 (99, 130, 115, 31, 19 s; at 0.55, 10.5 yr in 151 s); step + face section 35 yr of 500 and 14.25 of
  20; blend reaches 20 yr (17 to 29 s) and does not return from the 5-yr run. At 500 yr the delta has reached
  the outlet (outlet floodplain 3.17 m, water level 3 m); one to three single cells without a channel stand
  among cells with 6-m channels (97 at a_u 0.5; 95 and 98 at 0.75), and at a_u 0.5 the widths fall in pairs
  (1,969.1, 1,967.2, 1,959.3, 1,957.4 m), at 0.75 evenly.
  The run of 2026-11-28 (sand, x 2, Xi 1, banks 1e-6 yr, steps of 0.1 yr) still breaks the standard step:
  it returns only with centers at a_u 1, with the friction weight 0.75, and with the centered and blend forms
  on face sections. `breaker_probe.py`, step + centers 0.5: the first solve fails; condition number of the
  Jacobian 1.4e17 (the default form's at the same state 6.0e2); the weakest direction is not an alternation:
  thalweg up and depth down by the same amount, floodplain still, largest at the head and falling
  downstream (0.67, 0.16, 0.21, 0.12, 0.10 ...). The head's own friction slope in the head's reach
  (`_friction_weight_head = 1`) does not cure it. Not diagnosed further. step + face section at a_u 0.75
  returns from no case, the base-model comparisons included: not diagnosed (a fault of mine is not excluded).
  The alternation columns of the table are not to be read where a cell has no channel.
  Delft3D and HEC-RAS in a backwater: `analysis-solver-literature/backwater-sediment-delft-hecras.md` (agent;
  not checked by me).
  The default path keeps its arithmetic as it was written: a first version that summed the centered rows in
  another order differed at round-off and changed one test (`test_flow_after_edit`, the run with only the
  water surface kept: 5 channels formed, not 3), which shows how finely the count of formed channels hangs
  on the state.
- 2026-12-02, **why the standard step breaks the small-step run of 11-28** (AW: "Continue and diagnose item
  1"). `analysis-energy-forms/shape_mode.py`, `shape_mode_forms.py` and outputs. Each cell has three unknowns
  and two storage rows, so one direction per cell is left to the energy equation. Where the banks do not move
  within a step it is the depth (energy level changes with it, e = 1.0; friction slope s = -3e-5 per m;
  stiffness L s / e = -0.06). Where the banks respond within the step it is thalweg up and depth down by
  nearly the same amount at a still floodplain (the width following, the stored sediment unchanged), along
  which the energy level hardly changes and the friction slope does: L s / e = +3.0, +6.4, +25, +130, +2,866 at
  steps of 0.1, 0.25, 1, 5, 100 yr (banks 0.07 yr, Xi 1; the same within 10 % at Xi 0.1 and at banks 1e-6 yr),
  and -0.45 at 0.01 yr with banks 0.07 yr. With L s / e > 0 a disturbance of that direction dies out
  downstream, so it needs its condition at the head; the standard step has one root per reach and its one
  condition at the outlet, and multiplies the disturbance on the way up by (1 + z/2) / (z/2 - 1), z = L s / e:
  predicted -1.177 and -1.001 per cell at 1 and 100 yr, measured in the Jacobian's weakest direction -1.169
  and -1.020 (at 0.1 yr the local estimate does not hold: -6.2 against +1.39). Condition number of the
  Jacobian at the starting state (banks 0.07 yr, Xi 0.1; steps 0.01, 0.1, 0.25, 1, 5, 100 yr): centered
  1.1e2, 5.6e2, 5.8e2, 1.1e3, 5.7e3, 7.7e4; standard step 1.2e2, 2.7e17, 2.3e15, 8.4e10, 4.2e6, 1.4e7; blend
  (w = 1) 2.2e2, 1.1e3, 8.5e2, 1.3e3, 5.7e3, 8.7e4. So the standard step is worst at steps of 0.1 to 1 yr and
  a failed step that is halved moves towards them. The centered row has two roots (r^2 + 2 z r - 1 = 0), one
  for each end, and is well conditioned at every step length; its second root is the alternation of the
  backwater. The failure of 11-28 and the pairs of widths at long steps (root -1) are this one thing.
  Further (`norefusal_output.txt`, `blend_weights_output.txt`, `profile_*.txt`; `_allow_rising_energy`,
  trial, off): with the cells' own capacities no face section needs a falling energy line; with the refusal
  of rising energy lines taken away, the centered form and the blend at w = 0.1 to 0.35 return from all six
  cases (backwater to 500 yr in 10 to 19 s; gravel against the base model 0.1108 to 0.1205 m), but the
  centered form's result is not to be used: at 500 yr the drops of the energy line alternate 0.21 and 0.30 m
  along the whole reach, the bed with them, and the outlet node's water surface stands at 2.31 m under a
  water level of 3 m (its own energy is not in its own row). The blend at w = 0.35 holds the alternation to
  pairs (0.2537, 0.2537, 0.2525, 0.2525 m) but has the energy line rising by 0.095 m beside a cell without a
  channel. The blend at w = 1 is one face equation (one root) and breaks the small-step run with the cells'
  own capacities, as does w = 0.5. Under the blend with face sections the long-step backwater stops after
  30 yr with the least energy slope at 0.007 to 0.010 of the bed's near the outlet.
- 2026-12-02, **a three-cell face under the standard step** (AW: "do it", on my proposal of a second-order
  upstream-weighted sediment face). Trial, off: `_face_rule = "upwind2"`, with `_face_kappa` (-1: the slope
  from the two cells above; 0: Fromm; 1: the mean of the two cells) and `_face_limiter` ("none";
  "van_albada"; "bounded", a once-differentiable mean that keeps the face between its two cells). Only Qc and
  Qf are extrapolated; at a head and at a confluence (not exactly one cell above) the face is the mean of its
  two cells; beside a cell without a channel the cell's own load crosses the face (all three are my choices,
  for AW to confirm). Tests: `tests/test_three_cell_face.py` (6; the Jacobian test fails with the upstream
  cell's derivative left out). Suite 314 passed before the sixth test was added. Records in
  `analysis-energy-forms/`: `upwind2_condition.py`, `upwind2_jobs.sh` and `upwind2_output.txt`, `fill_gravel.py`
  and `fill_*.txt`, `profile_step_upwind2_*.txt`, `upwind2_breaker_probe.py`, `upwind2_negative_load.py`.
  Condition number of the Jacobian at the sand river's starting state (banks 0.07 yr, Xi 0.1; steps 0.01,
  0.1, 0.25, 1, 5, 100 yr): standard step with the mean of two cells 1.14e2, 2.30e17, 6.17e14, 1.90e9, 4.20e3,
  4.44e2; with kappa -1: 1.09e2, 8.48e2, 3.03e2, 1.36e2, 1.71e2, 1.43e3; kappa 0: 1.11e2, 1.45e3, 3.40e2,
  1.35e2, 1.48e2, 7.17e2; kappa 1/3: 1.12e2, 1.37e7, 4.06e2, 1.36e2, 1.45e2, 5.40e2; fully upstream (first
  order): 1.10e2, 8.54e2, 2.57e2, 1.42e2, 1.53e2, 7.20e2. Six cases, kappa -1 and 0 (no limiter): all return.
  Small-step run of 11-28: 14 steps, each in one part, 1 s. Against the base model, largest |floodplain - bed|:
  gravel 0.0576 m (kappa -1), 0.0719 m (kappa 0) (default 0.1494; fully upstream 1.0403); sand x 2 0.0764,
  0.0757; sand x 0.5 0.0120, 0.0118. Backwater: 0.25-yr steps to 20 yr in 7 s (80 parts); 5-yr steps to 500 yr
  in 13 to 14 s (102 to 103 parts). At 500 yr the widths above the delta fall evenly from node to node
  (1850.6, 1843.7, 1836.8, 1830.0 m at kappa -1; under the mean of two cells they stood in pairs: 1969.1,
  1967.2, 1959.3, 1957.4), and the drops of the energy line likewise (0.2421, 0.2413, 0.2404, 0.2396 m).
  Cells without a channel among cells with 6-m banks remain near the outlet (96 to 98 at kappa -1; 97 and
  100 at kappa 0): the erase-and-form machinery, open as before, and which cells they are changes with the
  variant. Gravel fill case (tapered Wong and Parker, Xi 0.01, banks 0.07 yr, 1-yr steps, budget 240 s, run
  beside other jobs): default 865 yr (881 parts, 16 failed solves); standard step with the mean of two cells
  1,409 yr (9 failed); fully upstream 2,000 yr in 178 s (8 failed); kappa -1 2,000 yr in 169 s (16 failed);
  kappa 0 2,000 yr in 170 s (17 failed). Before the rule beside channel-less cells, kappa -1 broke down near
  100 yr (109 yr in 127 s, 85 closings). **Not positive:** with no limiter the face load is negative in some
  trial states of the fill case (least seen -7.9e-3 m3/s at kappa -1, -3.5e-2 at kappa 0), where a trial
  state takes a gravel cell below its threshold of motion (own loads 1.2e-2, 2.1e-4, 1.3e-2 m3/s in cells 0
  to 2: 3/2 of the middle one less 1/2 of the one above is below zero). Whether an accepted state ever holds
  a negative face load is not checked. **The two limiters fail:** van Albada and the bounded mean both stall
  the small-step run in its first step (172 solves, 94 failed, in 40 s; larger smoothing scales do not cure
  it), and the fill case near 90 yr (92 and 85 yr in the budget; both before the rule beside channel-less
  cells); van Albada is also not positive (-1.1e-3). Their rows of the six cases other than the small-step run
  return (gravel 0.0729 and 0.0739 m). The rows of kappa 1/3, van Albada and the bounded mean in
  `upwind2_output.txt` predate the rule beside channel-less cells; those of kappa -1 and 0 follow it.
- 2026-12-02, **the gravel law at the threshold of motion** (AW: the negative face loads are "really a problem
  with the equation and its binary switch at the initiation of motion"; "For now, I would switch to Wilcock
  and Crowe. It could be good in the future to get the Meyer-Peter-Mueller equation running, and that might
  take some modifications."). `analysis-energy-forms/fill_gravel.py` now takes the law (environment LAW) and
  reports the least face load at the end of every step as well as in any trial state;
  `fill_<law>_<form>_<rule>_<kappa>.txt`. Gravel fill case, nine runs side by side, budget 240 s each (years
  reached; failed solves; least face load in a trial state; at the end of a step [m3/s]). Wilcock and Crowe:
  default 1,017 yr; 14; 2.8e-10; 1.4e-3. Three-cell kappa -1: 1,056 yr; 15; -3.3e-4; 8.9e-5. Kappa 0: 965 yr;
  13; -2.7e-5; 1.1e-4. Tapered Wong and Parker: default 2,000 yr; 16; 2.6e-4; 9.8e-3. Kappa -1: 1,231 yr; 16;
  -7.9e-3; 9.2e-4. Kappa 0: 2,000 yr; 17; -3.5e-2; 8.5e-4. Parker (1990): default 99 yr; 34; 1.9e-10; 8.4e-4.
  Kappa -1: 872 yr; 8; -3.3e-2; 4.8e-4. Kappa 0: did not pass 60 yr (24 failed solves, least trial load
  -2.9e+1). No state at the end of a step held a negative face load in any run that returned. Wilcock and
  Crowe makes the negative trial loads smaller and does not remove them. The supply is twice the initial
  section's load under each law, so the three laws do not fill the same river. The closure's default law
  (Wong and Parker, for the comparison with GRLP) is unchanged; the dynamic gravel runs are to use
  `transport_law="wilcock_crowe"` for now.
  **Held for later (AW):** Meyer-Peter and Mueller (Wong and Parker) running in the dynamic model, which may
  need changes. My untested proposal for it: take the stress, not the load, to the face and apply the law
  there, so that a face load cannot be negative.
- 2026-12-02, **AW's three decisions, and what stands in the way of the third.** (1) "Wilcock & Crowe for the
  dynamic model: sure." Not yet carried into the tests of the dynamic gravel river (they use the tapered
  law; their recorded numbers will move): next. (2) "Trial loads: could we adjust how we pick these to keep
  them >= 0?" Built: `_refuse_negative_loads` (on): a trial state at which the load at some face is negative
  (Qc + Qf; each apart under the Rouse partition) returns no residual, as one with a rising energy line does,
  and the solve shortens its step towards it. Gravel fill case with and without (`fill2_*.txt`, eight runs
  side by side): parts per year and failed solves the same in each pair (Wilcock and Crowe kappa -1: 15 and
  15 failed; kappa 0: 13 and 13; tapered: 16 and 16, 17 and 17), least load in a state the solver used
  9.5e-46 to 6.2e-12 m3/s against -3.5e-2 to -2.7e-5 without. Years reached in the shared budget differ
  both ways (957 against 781; 831 against 1,759) and are not a measure of its cost. Test:
  `test_a_trial_state_with_a_negative_face_load_is_refused`. (3) "Standard step with 3-cell face: default.
  Use your choices inside it because they work." **Not switched: under the standard step, channels that
  form in cells without one fill again, and cells stay without a channel.** With the two defaults switched,
  8 tests of 314 failed: two that test the face-section rule itself and one Jacobian test at a hand-set state
  (now pinned to those options; a fourth test at that state reads its identity with the refusal off); a
  recorded pattern of parts (`test_dynamic_runs`, filling river: [1, 1, 9, 3, 1, ...] against the first step
  alone in parts); the refinement ratio against the self-formed solver (gap 0.0416 m on 1-km cells, 0.0290 m
  on half cells: 0.70, test asks 0.6; the gaps were below 0.15 m before); and three on channel formation
  (`test_dynamic_confluence` channel-less tributary, both cases; `test_flow_after_edit`).
  `analysis-energy-forms/tributary_cut_probe.py`, `tributary_cut_output.txt`, `tributary_first_step.py`: twin
  tributaries, three cells stripped at the junction, 1,000 yr. Centered + face sections (default): formed 3,
  erased 0, none without a channel at the end. Centered + cells' capacities: formed 4, erased 1, none.
  Standard step + cells' capacities: formed 4, erased 2, cell 59 without. Standard step + three-cell face,
  kappa -1: formed 3, erased 2, cells 59 and 60 without; kappa 0: formed 4, erased 3, cells 55 and 60
  without. Blend (w = 1) + cells' capacities: formed 4, erased 3, cells 58 and 59 without. Centered +
  three-cell face and standard step + face sections did not return in 250 s. Whole tributary stripped
  (31 cells), 200 yr: default as in the test (at most 6 without); kappa -1 formed 39, erased 26, 18 without;
  kappa 0 formed 27, erased 13, 17 without. The channels are erased as filled or as too narrow within one or
  two parts of forming (bank 1.4 to 3.4 m, width 10 to 1,120 m at forming). The lone channel-less cells near
  the backwater's outlet at 500 yr are the same thing. Not diagnosed: the three forms that leave cells
  without a channel all hold the standard step's rows, and both that heal are the centered form; why is not
  known. Defaults left as they were (centered, face sections); 315 tests pass.
- 2026-12-02, later. AW: refusing a trial state with a negative load is itself a binary switch; could the
  face be chosen "logarithmically, or in any other way that keeps them greater than or equal to 0"? Built
  as a trial, `_face_log` (off): the three-cell slope taken on the logarithms of the loads, so the face is
  the cell's load times ratios of loads (kappa -1: own^1.5 / above^0.5), with a floor of 1e-12 m^3/s inside
  the ratios (my choice, a proposal). No refusal of negative loads in these runs. Jacobian against
  differences 5.1e-6 (kappa -1), 8.0e-6 (kappa 0); condition numbers at the uniform starting state the same
  as the linear face's (`logface_check_output.txt`). Under the standard step (`logface_output.txt`,
  `fill_log_*.txt`; linear face in parentheses): small-step run 14 steps each in one part, 1 s (same);
  gravel against the base model 0.0694 m at kappa -1, 0.0758 m at 0 (0.0576, 0.0719); sand x 2 0.0761,
  0.0756 m (0.0764, 0.0757); sand x 0.5 0.0120, 0.0118 m (same); backwater in 0.25-yr steps to 20 yr, 80
  parts (same); backwater in 5-yr steps to 500 yr: erased 0 and 0, width alternation 0.0001 (erased 3 and
  2, alternation 1.5), 109 and 103 parts (103, 102). Tributary, three cells stripped, 1,000 yr: kappa 0
  formed 3, erased 0, none without a channel (linear: cells 55, 60 without), the same at 5,000 yr; kappa -1
  formed 2, erased 2, cells 59, 60, 61 without (linear: 59, 60). Gravel fill case, 240 s, 18 runs on 16
  cores: Wilcock and Crowe 372 yr, 96 failed solves at kappa -1 and 431 yr, 114 failed at kappa 0 (linear
  with refusal: 957 yr, 15 failed; 952 yr, 13 failed); tapered Wong and Parker 640 yr, 63 failed at kappa
  -1 and 7 yr, 129 failed at kappa 0 (831 yr, 16; 1,795 yr, 17). Least load in any trial state 1.3e-45 to
  2.0e-18 m^3/s. Not diagnosed: why the gravel fill case fails more solves with the logarithmic face.
- 2026-12-02, later still. AW: "Instead of creating a linear extrapolated face, create a face that has the
  shape of the equation that you're solving", run with Meyer-Peter and Mueller and with Wilcock and Crowe.
  Built as a trial, `_face_rule = "law"`: what the transport law is a function of is carried to the face
  from three cells (by `_face_kappa`) and the law is applied there. Channel: width, hydraulic radius and
  slope, each as its own value times ratios (so none is negative). Floodplain: its width and slope the same
  way, and the depth of water over it linearly, negative where dry. (First version carried the floodplain's
  hydraulic radius as a ratio too; across the water's edge, dry above and wet below, that ratio is
  unbounded and the fill case did not finish its first years. The logarithmic face on loads,
  `_face_log`, has the same ratio in the floodplain's load.) Jacobian against differences 7.6e-6, 8.0e-6
  (`lawface_check_output.txt`). Under the standard step (`lawface_output.txt`), kappa -1 and 0: small-step
  run 14 steps each in one part; gravel against the base model (Wong and Parker) 0.0694, 0.0758 m; sand
  x 2 0.0761, 0.0756 m; sand x 0.5 0.0120, 0.0118 m; backwater 0.25-yr steps 80 parts each; backwater
  5-yr steps to 500 yr: kappa 0 erased 0, width alternation 0.0001, 103 parts; kappa -1 erased 1,
  alternation 1.5, 108 parts. Tributary, three cells stripped, 1,000 yr: kappa 0 formed 3, erased 0, none
  without a channel; kappa -1 formed 2, erased 2, cells 59, 60, 61 without. Gravel fill case, 240 s, 14
  runs side by side (`fill3_*.txt`; years reached | parts | failed solves):
  Wong and Parker (sharp threshold): law face kappa 0 752 | 778 | 16; kappa -1 33 | 156 | 100; linear
  three-cell face with refusal kappa 0 919 | 955 | 28, kappa -1 556 | 592 | 28 (least trial load -5.5e-2,
  -2.7e-2 m^3/s, refused); default (centered, face sections) 49 | 178 | 108.
  Wilcock and Crowe: law face kappa 0 244 | 281 | 33; kappa -1 26 | 95 | 68; linear kappa 0 612 | 625 |
  13, kappa -1 597 | 612 | 15; logarithmic face kappa 0 28 | 89 | 56, kappa -1 26 | 72 | 44; default 594 |
  605 | 10. Tapered Wong and Parker: law face kappa 0 644 | 671 | 23; kappa -1 449 | 477 | 25.
  No law-face trial state held a negative load (least 0 to 1.1e-14 m^3/s). Years reached in a wall budget
  is a noisy measure where a run stalls in bursts: the logarithmic face under Wilcock and Crowe at kappa 0
  follows one trajectory (5 yr at 35 parts, 28 failed solves in every run) and reached 431 yr in the
  earlier batch and 28 yr in this one. Not diagnosed: the failed solves of the law face under Wilcock and
  Crowe (year 2 of the fill case takes 12 parts at kappa 0).
- 2026-12-02, night. AW: diagnose the weighting; diagnose the failed solves under Wilcock and Crowe; merge
  into a way forward. Law face, standard step throughout.
  (1) Weighting, plain ratios (`weighting_sweep_output.txt`; kappa -1, -0.5, 0, 0.25, 0.5, 0.75, 1). Gap to
  the base model on 1-km cells, supply x 0.5: 0.0501, 0.0431, 0.0359, 0.0324, 0.0288, 0.0251, 0.0215 m;
  supply x 2: 0.0291, 0.0253, 0.0217, 0.0199, 0.0183, 0.0166, 0.0149 m (the default, centered with face
  sections: 0.0548 m at x 0.5). On half cells the gap falls less than in proportion (ratio 0.62 to 1.11 at
  x 0.5). Small-step run: every step in one part at kappa <= 0.25 (width alternation 0.065 to 0.068 up to
  kappa 0, 0.19 at 0.25); no return in 420 s at 0.5, 0.75, 1. Tributary (3 cells stripped, 1,000 yr): cells
  59, 60, 61 without a channel at kappa -1; none at every other. Backwater, 5-yr steps to 500 yr: a channel
  erased at kappa -1 (1) and 0.75 (2), none at the others. Gravel fill, 200 s, years reached | failed
  solves: Wong and Parker 33 | 100, 20 | 95, 642 | 16, 59 | 44, 505 | 28, 922 | 14, 1,126 | 27; Wilcock and
  Crowe 27 | 80, 27 | 74, 319 | 34, 148 | 42, 146 | 41, 27 | 62, 942 | 13: not monotone in kappa.
  (2) Failed solves under Wilcock and Crowe (agent; `wc_diagnosis/REPORT.md`, numbers UNVERIFIED by me
  beyond what (3) reruns): the head channel fills to a bank of 1 to 4 mm and its width falls to the least
  width (45.69 m to 0.00967 m in one evaluation); the face width below the next cell, own times
  (below / above)^(1/4) at kappa 0, grows by 9.8 to 102 times, the face carries 25 to 114 times the cell's
  load, the Jacobian's condition number goes from 2.1e5 to 1.3e11 and the line search gives out. Of 15
  failing solves restarted from their saved states, 0 converge as built and 15 with any change to the width
  rule alone; 3 with hydraulic radius and slopes carried linearly; 0 with the floodplain depth changed.
  Jacobian accurate (2.3e-4 against 1.05e2); no refused trial states. Only kappa 1 has no ratio to the cell
  above, which is what (1) shows.
  (3) Remedy, `_face_ratio`: each ratio of two cells written as twice the one over their sum (the same to
  first order, never more than 2). On every carried quantity (`"bounded"`, `weighting_sweep_bounded_output.txt`):
  worse; gap at supply x 2 0.077 to 0.090 m, Wong and Parker fill 27 to 69 yr at kappa <= 0.5. On the widths
  alone (`"bounded_width"`, now the setting; `bounded_width_output.txt`), kappa 0: Wilcock and Crowe fill
  1,707 yr in 200 s, 12 failed solves (plain ratios 319 yr, 34; linear three-cell face 612 yr, 13 and default
  594 yr, 10 in the earlier batch of 14 runs); tributary formed 3, erased 0, none without a channel;
  backwater 500 yr erased 0, alternation 0.0001; small-step run in whole steps; gap 0.0326 m (x 0.5),
  0.0259 m (x 2). Kappa -0.5: Wilcock and Crowe 1,654 yr, 7 failed; tributary leaves cells 59, 61.
  Wong and Parker (sharp threshold) with the bounded widths: 35 yr, 168 failed solves, 26 closings at
  kappa 0 (plain ratios: 642 yr, 16, 2 closings); not diagnosed. Across all the fill runs the ones that
  stall are the ones with many closings (7 to 29) or, under Wilcock and Crowe with plain ratios, none.
  Not run: the tapered Wong and Parker law and Parker (1990) with the bounded widths; the full test of
  the refinement ratio; the 31-cell tributary.

**2026-12-03. Course change and switch of defaults.** AW: simple models first, benchmarked against outside
models; the record is `PLAN-simple-models-and-width-bridge.md` (Progress). The solver's defaults are now the
standard step and the transport law at the face from three cells (kappa 0, bounded widths), commit be9eb8a.
Measured under them: gap to the base model on gravel 0.0326, 0.0268, 0.0253 m at 1000, 500, 250 m cells
(floor near 0.025 m); filling river head rise 15.5551 m (13.9720 m before). Gravel fill case, 200-s budget
on a loaded machine, failed solves new against old defaults: tapered Wong and Parker 36 against 9, Parker
1990 31 against 8; sharp Wong and Parker 32; Wilcock and Crowe 12 (258 yr). Not diagnosed. Found on the way:
a fixed-width start with flow over low banks took the in-bank depth (fixed, 29b9542); the standard step has
no answer where normal flow is supercritical, and nothing detects that.

**2026-12-03, evening. Devices of the outside codes, tried.** Record with every number:
`analysis-outside-lessons/README.md`. Gravel fill case, failed solves by year 20 (tapered Wong and Parker) and
by year 60 (Wilcock and Crowe): defaults 36, 12; friction weight 0.55: 20, 10 (gap to the base model 0.1233 m
against 0.0259 m); donor-cell face 6, 10 (gap 0.9440 m); kappa -1: 8, 19; no velocity head 7, 4; tapered bank
threshold 28, 4; steps of 0.1 yr 11, 15; cells of 250 and 100 m (W-P) 30, 75; pseudo-time and damped steps 36,
36; erasing a channel that Newton's step would close and solving again: stops in the supercritical error.
Where the solves fail, the head has no channel and the flow over the floor is at critical flow (least dE/dh,
median -0.028); 24 of the 36 are in year 19, around a channel 5 to 9 m wide in cell 2 and channels 186 m wide
formed and erased within the year in cells 0 and 1. Supercritical flow is now told (5e980c9). 348 tests.

**2026-12-03, night. Near-critical flow is not the cause of the fill case's failed solves.** Record:
`analysis-partial-inertia/README.md`. Velocity head faded by 1 - Fr^m (m 10, 4, 2): 29, 40, 32 failed solves
(tapered Wong and Parker, 20 yr; defaults 36) and 12, 13, 5 (Wilcock and Crowe, 60 yr; defaults 12); velocity
head times 0.75, 0.5, 0.25: 34, 36, 33 and 22, 4, 4; alpha = 1: 125 by year 8 and 16; velocity head from the
width before the step: 42 and 13. Only a velocity head of zero gives 7 and 4. The reading of the entry above
(near-critical flow) is withdrawn. Golden tests against the SOBEK-RE solver added (6; `test_golden_sobekre.py`).
AW: stay coupled and implicit; MASCARET for validation.


**2026-12-03, late night. Transcritical flow on a fixed bed.** Record: `analysis-partial-inertia/README.md`
(last section), `NOTE-velocity-head-fade.md` (source and form of the fading). Flow alone over three fixed beds
(uniform at Froude 1.28, a break from Froude 0.45 to 1.28, the reverse with a jump) against a mixed-regime
reference on 2-m nodes. Default friction weight: 11 of 18 solves converge without the fading, 54 of 54 with
it (21 iterations or fewer; two starts agree to 4e-10 m); faded depths on 10-m nodes within 0.0014 of the
depth more than 500 m from the break or jump. On 1,000-m nodes the depth is wrong with or without it (9.6 to
10.0 times the depth above the break; 0.63 to 0.93 at the jump); with the friction slope of the upper node
alone, 0.15 at the break node and 0.0023 to 0.0072 at the jump, every solve converging without the fading.
Trial option `_inertia_fade` in the solver, off by default (448beee; removed 2026-12-04, replaced by `_energy_floor`). Proposed, not built: a friction weight
set by cell length over backwater length.

**2026-12-03, late night, second entry. Plan T built as trial options.** Record:
`analysis-partial-inertia/README.md` (four sections added), tests `tests/test_mixed_regime_flow.py` (9).
`_friction_fit = 10/3`: friction weight fitted to reach length over backwater length, inside Newton, with the
face of the rule "law" reaching to its neighbors by 2 (1 - psi). Fixed beds, 1,000-m nodes, with the fading:
0.0340 (break, far) and 0.0040 (jump) against 9.6131 and 0.6372. Gap to the base model with the weight alone
0.0121 / 0.0243 m (supply x 2 / x 0.5; defaults 0.0259 / 0.0326 m); without the face following, 0.9704 /
0.5030 m. Fixed-width gravel at Froude 1.37: 50 yr in 50 steps, head -3.0082 and -7.6291 m against the
finite-volume solver's -3.0021 and -7.6030 m (it stopped at 3 yr and 0 yr). Sand backwater: within 0.0001 m
of the defaults. Fill case: failed solves 24 (36) and 12 (12); head floodplain at 20 yr (Wilcock and Crowe)
511.8109 / 510.6797 / 510.0842 m on 1,000 / 500 / 250 m against the defaults' 510.2996 / 509.8486 /
509.6076 m. A critical-depth control: not adopted. Defaults unchanged.
