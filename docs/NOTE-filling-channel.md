> **2026-11-29: the seed described below no longer exists.** A cell whose channel fills has no channel; one
> forms again as the smallest channel that does not heal (`CHECKLIST-gravel-river.md`, log of that date).

# A channel that fills: what the sand benchmark showed, and what was done about it

**2026-11-28, later: the smallest channel a cell keeps is no longer one grain deep and two wide.** It is the seed: as deep as the roughness height that the floodplain's Manning's n implies and 20 times as wide (AW; `analysis-gravel-threshold/DIAGNOSIS.md`). Where this note says "one grain", read "the seed's depth"; its runs predate the change.

First written 2026-11-27 at AW's request ("please document this in a useful way"); **rewritten the same day after
stage 3's first work changed its main conclusion, and revised again that day when AW replaced the rule for where
arriving sediment goes (Sect. 4, cause 4).** The working records, with every script and output, are
`analysis-stage2-benchmark/README.md` and `analysis-stage3-closing/README.md`. Numbers here are from those output
files. Branch `feature/dynamic-width`.

**Revised 2026-11-28: sediment now crosses each face at the capacity of the section there (AW's proposal; Sect. 4,
cause 5; record in `analysis-face-sections/README.md`), and, later that day, every energy slope is a drop of
the energy line, at faces and at centers (AW; `analysis-centered-slope/README.md`).** Solver at f269b62. Sects. 1
and 4 are current; the table of Sect. 3 is of 5045a44. Sects.
5, 6 and 7 hold runs made at 93dd6df and 29a6db0, before that change, and have not been rerun; each says so.

## 1. In brief

- The dynamic model returns to GRLP and SRLP at steady state and in transients, on gravel and on sand, at every
  step length tried from 0.1 to 1,000 yr.
- The sand river's failures had **three causes in the solver and two in the model**, all now fixed:
  1. banks faster than the time step (the width equation as a constraint);
  2. a Jacobian that was 44 % wrong beside the bank-stress threshold;
  3. no equation for a channel that has filled (now: a notch one grain deep);
  4. the rule for where arriving sediment goes, channel or floodplain;
  5. sediment leaving a cell at the capacity of that cell's section alone, so that a sheet-flow cell and a
     channel cell had no section between them (now: the section at the face, with the mean shape of the two).
- **At full exchange and with fast banks the head channel does not fill.** It runs overbank, widens, and returns
  towards bankfull, as SRLP's implicit channel does. The filling reported in the first version of this note, and
  the feedback offered to explain it, belonged to the first arrival rule (cause 4).
- **At weak exchange the sand river no longer breaks into alternating filled cells and channel cells.** With the
  supply doubled, no cell fills in 2,000 yr of 1-yr steps and no solve fails, at $\Xi = 0.1$ and at $\Xi = 0$.
- **With energy slopes taken from the energy line at faces and at centers, the dynamic model is closer to the
  base model than it has been:** 0.15 m over 89.3 m of bed change on 1-km gravel cells (1.0 m before the face
  sections; 4.0 m with the face sections and a one-sided slope).
- An alternation of channel width from cell to cell, of about 3.5 %, remains at $\Xi = 0$.
- Still failing or slow: the gravel river at $\Xi = 0.01$ once its head has filled, and any run in which the
  channel reaches its valley walls. The sweep of Sect. 7 has not been rerun.

## 2. The setting

| | Gravel river | Sand river |
|---|---|---|
| Grain size | 30 mm | 0.5 mm |
| Discharge | 100 m³/s | 12,000 m³/s |
| Initial slope | 0.005 | 1.5e-4 |
| Valley width | 500 m | 20 km |
| Self-formed channel | 103.7 m wide, 0.588 m deep | 2,429.7 m wide, 4.895 m deep |
| Cells | 101 of 1 km | 101 of 2 km |

Both start at equilibrium; the supply at the head is then changed. Unless noted: full exchange ($\Xi = 1$), the
narrowing default ($k_n = 8\,\Xi$), and banks that respond in a millionth of a year, the limit in which the
dynamic model should return to the base models.

## 3. What works now

**Steady state** (`analysis-stage2-benchmark/steady_output.txt`). The solver's steady slope, width and bank
height equal those computed apart from the solver to within 7e-9 at every node, in all 14 runs, and the channel
ends bankfull. At the fastest banks they are the base model's: slope and width ratios of 0.99911 and 0.99873
(gravel, supply doubled), 0.99973 and 0.99961 (gravel, halved), 1.00000 and 1.00000 (sand, both).

**Transients** (`transient_output.txt`): the dynamic valley floor against the finite-volume base model, and the
two base models (finite volume; the GRLP / SRLP form) against each other.

| River, supply, step | Bed change | Dynamic against base | Base models against each other |
|---|---|---|---|
| Gravel, doubled, 25 yr | 90.57 m | 4.027 m | 2.142 m |
| Gravel, halved, 25 yr | 46.88 m | 2.133 m | 1.179 m |
| Sand, doubled, 250 yr | 24.88 m | 0.023 m | 0.728 m |
| Sand, doubled, 25 yr | 25.44 m | 0.023 m | 0.244 m |
| Sand, halved, 25 yr | 12.02 m | 0.028 m | 0.107 m |

Before the face sections (cause 5) the "dynamic against base" column read 1.041, 0.486, 0.015, 0.015 and 0.029 m.
Under grid refinement the face scheme, the scheme before it, and the base model close on the same head elevation
(596.2 to 596.3 m for the gravel river with its supply doubled), each in proportion to the cell length; on 1-km
cells they stand 5.9, 3.0 and 2.0 m from it (`analysis-face-sections/refine_output.txt`).

**Step length** (`sand_closing_head_output.txt`, at 93dd6df, not rerun): sand with the supply doubled converges at
steps of 1,000, 250, 100, 50, 25, 5, 1 and 0.1 yr, with no solve failing. Before, it failed from 1 to 25 yr.

## 4. The five causes

**1. Banks faster than the step** (fixed at db1a23d). With fast banks the bank stress sits a hair above its
threshold, so the width equation tolerates only a hair's change in stress. Corrections to bed, depth and width
together left it by an amount growing as the square of the correction, and the search accepted only slivers. Now
each cell's width equation, which involves that cell alone, is solved exactly at every trial state, and the main
iteration corrects bed and depth. Sand, supply doubled, 250-yr steps: 31 of 70 solves failed before; none of 8
now.

**2. A wrong Jacobian beside the bank threshold** (fixed at 3101596). At a cell whose bank stress was within a
part in ten billion of its threshold, the Jacobian's own differences of the widening rate stepped across the
threshold; one entry was 0.579 where differences of the residual gave 0.262. The width is now differenced through
its root. The run that crawled to a stop at 1.3 yr converged there in five iterations.

**3. No equation for a filled channel** (fixed at 7f14146). Two lower bounds are now part of the solve: the
channel is never narrower than twice its bank height, and its bank never lower than one grain. A filled channel
is that notch; the rest of its cell is one surface, and the whole-cell balance spreads over it what the notch
cannot hold. A gravel channel with no exchange and a doubled supply now comes down to a bank height of one grain
(0.0300 m) at 0.08 yr and stays there, every step converging (20 iterations in the first step, 2 to 4 once the
channel is a notch) and conserving bed material (`analysis-stage3-closing/gravel_closure_output.txt`). Before the
bounds, that run stopped at 0.28 yr. (With the arrival rule of 76617c9, which sent part of the supply to the
floodplain with the water, the notch was reached at 0.26 yr; gravel's floodplain transports nothing, so the whole
supply now enters the channel.)

**4. Where arriving sediment goes** (AW's rule, 2026-11-27; 29f22aa and 93dd6df). Each cell's channel and
floodplain transport at their own capacities, from that cell's hydraulics alone. What must be given is where the
load from upstream arrives. Three rules have been in the solver:

| | Channel load | Floodplain load | Supply at the head |
|---|---|---|---|
| First (to 7f14146) | to the channel | to the floodplain | all to the channel |
| Second (eaaa9a9; mine) | leaves the channel in proportion to the water that leaves it | returns in proportion to the water that returns | divided as the water |
| **Now (93dd6df; AW's)** | leaves with the water that leaves, at the concentration of the layer above the banks | returns in proportion to the water that returns | divided as the head section divides its own transport |

Under the first rule a doubled sand supply filled the head channel, and the sheet's load then landed on the next
cell's floodplain while that cell's channel, holding all of the water, received nothing. The second rule assumed
the load evenly mixed through the water. AW: that "depends on the Rouse number of the sediment"; the transport law
gives the sediment discharge and the Rouse profile says where in the water column it is, so "the two are
complementary". The water that goes over a bank comes from above the bank top and carries the mean concentration
of that layer (`TransportClosure.load_above`), and never more than the load that stands there. AW also agreed that
where a sheet flow meets a cell with a real channel, the flow and its load funnel into that channel.

For the two test rivers almost nothing stands above the banks:

| | Settling velocity | Rouse number | Part of the load above 0.84 of the depth |
|---|---|---|---|
| Sand river (0.5 mm, 4.895 m deep, slope 1.5e-4) | 0.0710 m/s | 2.04 | 1.07e-4 |
| Gravel river (30 mm, 0.588 m deep, slope 0.005) | 0.804 m/s | 11.54 | below 1e-15 |

**Choices in this rule that are mine, for AW to accept or change:** settling velocity by Ferguson and Church
(2004); the base of the Rouse profile at 0.05 of the depth; velocity uniform over the depth (with a logarithmic
profile the sand river's part above 0.84 of the depth is 1.32e-4); the concentration above the banks taken at the
upstream section of each pair; the supply at the head divided as that section's transport, with the total held.

**5. A face with the shape of the cell above it** (AW's proposal, 2026-11-28; dc10873). Until then the sediment
leaving a cell was the capacity of that cell's own section, handed whole to the next cell, and the arrival rule of
cause 4 reconciled the two sections. Where a sheet-flow cell met a channel cell, the rule sent the whole of the
sheet's load into the channel with its water: a switch. At weak exchange the sand river broke into filled cells
and channel cells in alternation (every second cell from 2 to 44 at $\Xi = 0.1$). AW: "the channel hydraulic
geometry in any given cell refers to the geometry in the center of that cell ... we have and must require a
continuous change in hydraulic geometry from the cell upstream through the present cell to the cell downstream."

Now the sediment crossing a face is the capacity of the section at the face: the mean bank height and channel
width of its two cells, the energy slope of the reach between them, and the flow depth at which that section
carries the discharge at that slope. Channel load crosses to channel and floodplain load to floodplain. The rule
of cause 4 remains for the water that moves sideways inside a cell, between its two faces.

Energy slopes are drops of the energy line (AW, 2026-11-28: "it sounds like the answer is to calculate the energy
slope on the faces"). That of a face is the drop between its two centers over their distance; that of a center is
the drop from the node above it to the node below. Two rules came before it. With the slope of a reach as the
mean of its two centers' friction slopes, a channel shape alternating from cell to cell changed nothing at any
face and the solve could not hold it. With the slope of a reach as the friction slope of its upstream center
alone, the solve held and the sand river ran, but the rule is one-sided, AW did not accept it, and it cost 4.0 m
on 1-km gravel cells (`analysis-face-sections/README.md`, `analysis-centered-slope/README.md`).

| Sand, supply doubled, 1-yr steps | Before | Face sections, one-sided slope | Face sections, slopes from the energy line |
|---|---|---|---|
| $\Xi = 0.1$ | notch at every second cell from 2 to 44; 91 failed solves in 634 yr | no cell fills; no failed solve in 2,000 yr | the same |
| $\Xi = 0$ | notch cells 0, 2, ..., 54; 64 failed solves in 720 yr | no cell fills for 1,440 yr, then the whole reach is a sheet; 2 failed solves in 2,000 yr | no cell fills in 2,000 yr; no failed solve; the shoalest channel falls to 0.088 of its flow depth at 1,299 yr and deepens again |

**AW's rulings (2026-11-28):** the flow depth at the face solved and not interpolated, accepted; the outlet cell's
own section for what leaves the reach, accepted; the exchange and the width law at the cell's own section,
accepted. **Mine, for AW:** at a confluence each node above counts by its share of their discharge; the head's
slope is that of the face below it.

## 5. What the head channel does

*Runs of this section: solver at 93dd6df, before the face sections (cause 5). Not rerun.*

`analysis-stage3-closing/check_head_cell_output.txt`: sand, supply doubled, full exchange, banks responding in a
millionth of a year; head cell.

| Time | Bank height / flow depth, steps of 0.1 yr | The same, steps of 0.2 yr | Width, 0.1 yr |
|---|---|---|---|
| start | 1.0000 | 1.0000 | 2,430 m |
| 1 yr | 0.7293 | 0.7367 | 4,599 m |
| 2 yr | 0.6646 | 0.6704 | 4,841 m |
| 2.4 yr | 0.6611 | 0.6656 | 4,959 m |
| 4 yr | 0.6926 | 0.6929 | 5,400 m |
| 6 yr | 0.7472 | 0.7463 | 5,711 m |

The channel widens, runs overbank by up to a third of its depth at about two and a half years, and turns back
towards bankfull as it goes on widening. It does not fill. Two step lengths agree. Under the second rule the
excursion was half as deep (0.8412 at 1 yr), because part of the channel's load left with the water.

Steps of 0.2 yr take 2 to 4 iterations each. Steps of 0.1 yr take 2 to 5 up to 2.1 yr and then 8 to 34 (mean 21),
from the time the head's bank height stops falling; both runs converge at every step and agree. The cause has not
been diagnosed (under the second rule the same run took 12 to 31, on the switch between water returning and
water leaving).

**What the first version of this note said, and why it was wrong.** It reported the head channel filling within
about a year and a half (bank height 1.29 m after one year), called that the equations' own dynamics, and explained
it by a feedback in which bank erosion returns to the channel what a rise of the bed stores. Those runs were
right for the equations as then written, with the first arrival rule. The sign reversal measured in
`storage_sign_output.txt` was real for that system and has not been measured again for this one.

**Which change keeps the head channel open** (`analysis-stage3-closing/which_cause_output.txt`; AW asked,
2026-11-27). The same run on the same solver, with the parts of the arrival rule switched off one at a time:

| Returning water brings its load | Supply divided at the head | Rouse profile for leaving water | Head channel | Run |
|---|---|---|---|---|
| on | on | on | open; lowest bank height / depth 0.6656 at 2.4 yr | reaches 6 yr |
| on | on | off | open; 0.6656 at 2.4 yr | reaches 6 yr |
| off | on | on or off | open; 0.6820 at 2.2 yr | reaches 6 yr |
| on | off | on or off | **fills to the notch by 1.4 yr** | reaches 6 yr |
| off | off | off (the first rule) | **fills to the notch by 1.5 yr** | stops at 2.3 yr |

1. **The division of the supply at the head decides whether the head channel stays open.** With it, the channel
   stays open whatever the other two parts do; without it, the channel fills whatever they do. The share of the
   supply that goes to the floodplain is small: 0.0074 at 0.2 yr, 0.0709 at 1 yr, 0.1198 at 2.4 yr, 0.0489 at
   6 yr, while 9 to 33 % of the water was overbank.
2. **Returning water bringing its load decides whether a run survives a filled channel.** With the head filled,
   the run goes on to 6 yr when the sheet's load enters the channel below, and stops at 2.3 yr when it does not.
3. **The Rouse profile changes nothing here** (Rouse number 2.04); it would for finer sediment.
4. **The solver's two bounds are not active in any run in which the channel stays open** (no cell at the notch, none
   at the 2:1 width). They are what lets the two filling runs pass through closure. The correction to the
   Jacobian changes whether a step converges and not what it converges to.


## 6. Does the equilibrium have a channel?

AW, 2026-11-27: "would it be clear in a calculation if the equilibrium just happens to be that the channel
doesn't exist?" It is, by two tests that need no new parameter.

1. **The banks cannot hold a channel.** Widening and narrowing balance at no width wider than twice the depth.
   The solver computes this at the start of a run and refuses to start, stating the $k_w$ and $k_n$ that would
   work.
2. **No channel could move the sediment.** Even a channel of 2:1 carrying the whole discharge is below the
   threshold of motion at the slope available: the lake of `DESIGN-evolving-channel.md`, hole 8. For sand, which
   has no threshold of motion, this never applies.

If neither holds, the equilibrium has a channel, and the same calculation gives its width, depth and slope
(`dynamic_steady` in `tests/test_dynamic_against_base.py`).

With the two bounds of cause 3 this needs no separate rule in the solver: a notch reopens by the same equations
when it can carry more than it receives, and its width then grows with its bank height at 2:1 until the banks
widen it further. That reopening has not yet been run.

## 7. What still fails (`analysis-stage3-closing/sweep_output.txt`)

*This sweep: solver at 29a6db0, before the face sections (cause 5). Not rerun; the weak-exchange sand runs that
stop here now finish (`analysis-face-sections/README.md`).*

Aggradation with fast banks, eight steps of 250 yr and eighty of 25 yr, each run given 20 s of wall time. Solver at
29a6db0 (AW's arrival rule). The machine was running other jobs during this sweep, so a run near its 20 s may have
stopped for that reason alone.

| | Finishes | Stops |
|---|---|---|
| Gravel, supply doubled | $\Xi$ from 1 to 0.03 at 250 yr; from 1 to 0.1 at 25 yr | weaker exchange |
| Sand, supply doubled | $\Xi = 1$ | $\Xi \le 0.3$ |
| Gravel, supply five-fold | | at $\Xi \ge 0.03$ (250 yr) or 0.1 (25 yr) the channel reaches its valley walls, which the solver refuses; weaker exchange stops |
| Sand, supply five-fold | | every run stops |

Where they finish, bed material is conserved to between 1e-9 and 1e-14 per step and no cell closes. In the stopped
sand runs at 25 yr, one to four cells had come down to the notch (bank height one grain, 0.0005 m) in the
state where the run stopped: at weak exchange the channel does fill, as AW expected. Under the second arrival rule
more of these runs finished (gravel down to $\Xi = 0.01$, sand at 0.3), because that rule moved the channel's load
onto the floodplain with the water. The stopped runs have not been diagnosed; a stop may be slowness and not
failure.

## 8. To reproduce

With `/home/awickert/anaconda3/bin/python`, from the directory named:

| Script | Shows |
|---|---|
| `analysis-stage2-benchmark/steady.py`, `transient.py`, `sand_closing_head.py` | Sect. 3 |
| `analysis-stage3-closing/check_head_cell.py 6` | Sect. 5 |
| `analysis-stage3-closing/gravel_closure.py` | cause 3 |
| `analysis-stage3-closing/which_cause.py` | Sect. 5, which change keeps the channel open (about 2 minutes) |
| `analysis-stage3-closing/sweep.py` | Sect. 7 (about 15 minutes) |
| `analysis-face-sections/refine.py`, `face_capacity.py`, `final_pattern.py`; `analysis-stage3-closing/fill_steepen_reopen.py` | Sect. 4, cause 5 |

Tests: 252 in the suite; `tests/test_face_sections.py` for cause 5; those of this work are in `tests/test_dynamic_against_base.py`,
`tests/test_evolving_channel.py`, `tests/test_dynamic_guard.py`, `tests/test_arrival_rule.py` and
`tests/test_rouse_profile.py`.
