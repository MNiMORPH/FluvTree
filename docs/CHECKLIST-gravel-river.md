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
  fails within 20 yr; not examined).
- [ ] **4. The starting channel with relief.** It is found as for a flat floodplain, so a run with relief starts
  out of balance (bank stress 0.99 of its threshold; narrowing and no widening).
- [ ] **5. Relief as an option.** Now a trial switch (`_floodplain_relief`). Needs AW's choice of its shape (an even
  spread was used) and of how its size is set, and tests.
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
