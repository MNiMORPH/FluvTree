# Flow over a fixed bed between fixed banks: the suite and what it shows

2026-12-03, at AW's request: "Let's finish making a fully working model for a
stable bed and banks... Generate a comprehensive suite of tests across Froude
number, with spatially uniform and varying geometries of channel and
floodplain, and anything else."

## What exists

| File | Role |
|---|---|
| `tests/mixed_regime_cases.py` | the 36 cases, the reference method, the solver set up on a case |
| `tests/golden/mixed_regime_reference.npz` | the reference depths (generator `generate_mixed_regime_reference.py`, 10 s) |
| `tests/test_fixed_channel_flow.py` | 111 tests: every case on 1,000, 100 and 10 m nodes, with the two options |
| `scorecard.py`, `scorecard_output.txt` | every case, spacing and setting, with every column defined (9 s) |
| `fade_choices_output.txt` | the scorecard's summary under six choices of the fading's two numbers |

Run: `python tests/run_tests.py fixed-channel` (14 s).

Under test is the flow-only solve of the evolving-channel solver with its
width held (`_flow_only`), not `GraduallyVariedFlow`.

## The cases

One reach of 20 km, 100 m3/s, channel 100 m wide, gravel friction.

| Group | Cases | What varies |
|---|---|---|
| U | 7 | uniform, in bank: Froude 0.2, 0.5, 0.8, 0.95, 1.05, 1.3, 2 |
| L | 4 | a water level imposed at base level: backwater and drawdown at Froude 0.5, backwater at 0.95, a reach at Froude 1.3 drowned from below (jump inside the reach) |
| S | 9 | bed slope changes: through critical depth, a jump, within one regime (0.3 to 0.7, 1.2 to 2, 2 to 1.2), barely across (0.8 to 1.1, 1.1 to 0.8), and two changes 2 km apart |
| W | 7 | channel width: narrowing and widening by half at Froude 0.5 and 1.5, a throat of 40 m, a width that waves by 30 % |
| F | 7 | flow over the floodplain: uniform, a valley that narrows by half, banks that fall so that the flow leaves the channel, a backwater, a break and a jump |
| Q | 2 | discharge 100 then 150 m3/s, at Froude 0.5 and 1.3 |

The reference is the method of HEC-RAS for mixed flow on 2-m nodes. It is not
an outside model; MASCARET's transcritical kernel agrees with it on three
in-bank cases (`../analysis-mascaret-transcritical`). Against 1-m nodes it
moves by at most 2.2e-3 of the depth (beside a break). In five F cases the
specific energy of the section has two minima; the flow in them is far above
both.

Not in the suite: a confluence; roughness that differs between channel and
floodplain; Debord's interaction; a floodplain with relief; unsteady flow.

## Measured (`scorecard_output.txt`)

Cases of 36 in which Newton's iteration reaches one answer from two starts,
and of those the ones within 0.01 and 0.05 of the reference depth away from
the changes ("far"):

| Nodes | Setting | One answer | < 0.01 | < 0.05 |
|---|---|---|---|---|
| 1,000 m | defaults | 36 | 15 | 23 |
| 1,000 m | both options | 36 | 27 | 36 |
| 100 m | defaults | 25 | 15 | 20 |
| 100 m | both options | 36 | 34 | 36 |
| 10 m | defaults | 16 | 15 | 16 |
| 10 m | both options | 36 | 35 | 35 |

- With both options every one of the 108 solves reaches one answer. The
  fading alone does that too; the fitted weight alone does not on 10-m nodes
  (16).
- Under the defaults the errors on 1,000-m nodes reach 24 times the depth
  (S_Fr1.2_to_2) and 21 times (F_break); with both options the largest "far"
  error is 0.0363.
- Over all nodes, with both options, the largest error is 0.43: the node of a
  jump (drawn as a ramp) or of a break (its cell's normal depth).
- **The one case outside the tolerances:** the backwater at Froude 0.95 on
  10-m nodes, 0.083 with the fading against 0.011 without. At Froude 0.95 the
  fading (m 10, F_T 1) keeps 40 % of the velocity head. This is the cost of
  the fading on resolved cells between Froude 0.8 and 1.

## Two things built on the way

- **The reach to base level** under a given water level took the outlet
  node's own friction slope (first order in the reach's length: 0.039 of the
  depth on 1,000-m nodes and 0.023 on 100-m nodes in L_Fr0.5_high, under the
  defaults too). With the fitted weight that reach is now a reach like the
  others, with the friction slope of the section at base level (0.0048 and
  0.0052): `_outlet_fit = True`, which the suite sets. It is OFF unless set,
  because on a mobile bed it is half of a pair
  (`sand_outlet_refinement.py`, output beside it): the sand backwater's flow
  depth near the outlet is then closer to its refined value (7.0562 m against
  7.0576 m on 2-km cells; 7.0559 to 7.0560 m refined), but the rise of the bed
  at the head after 500 yr becomes first order in the cell (1.4393, 1.6337,
  1.6904, 1.7189 m on 4, 2, 1, 0.5 km against 1.7252, 1.7335, 1.7410,
  1.7443 m). Reading (hypothesis, the same as for the faces inside the reach):
  the sediment face below the outlet node still takes the node's own section,
  which belongs with the node's own friction slope. To build before mobile
  beds use it: that face from the node and the section at base level.
- **The fading's two numbers** (`fade_choices_output.txt`), both options, 10-m
  nodes, one answer of 36 and the error of the Froude-0.95 backwater:
  m 4, F_T 0.8: 36 and 0.19; m 10, F_T 1: 36 and 0.083; m 32, F_T 1: 33 and
  0.029; m 10, F_T 1.2: 34 and 0.030; m 20, F_T 1.1: 32 and 0.017; m 32,
  F_T 1.2: 32 and 0.011. Sharper fading is more accurate below critical flow
  and loses solves, as the HEC-RAS manual says. (10, 1) is the proposal.

## The fading by cell length over backwater length (trial, AW's idea, same night)

AW: "Can we compute backwater length and use this preemptively to determine
whether the fade is needed or not, as a function of ratio of DX/backwater
length?" Built as a trial option, off by default: `_fade_fit = kappa_f`. The
fading's factor becomes sigma_eff = 1 - w (1 - sigma), with
w = 2 (1 - psi(r)), r = kappa_f L S / h of the node (L the reach below it):
w = 1 where the cell is short against the backwater length (the fading as it
is), w = 0 where it is long (all of the velocity head). The specific energy
stays a function of the node's own state. Output:
`fade_by_cell_length_output.txt` (scorecard, both options, FADE 10,1), and the
gap to the base model on gravel, supply x 2
(`../analysis-outside-lessons/gap_trial.py`).

| kappa_f | One answer, of 36: 1,000 / 100 / 10 m | Far < 0.01: 1,000 / 100 / 10 m | Froude-0.95 backwater: 1,000 / 100 / 10 m | Gap, 1 km |
|---|---|---|---|---|
| none (the fading everywhere) | 36 / 36 / 36 | 27 / 34 / 35 | 0.0019 / 0.0158 / 0.0829 | 0.0200 m |
| 10/3 (the weight's own) | 36 / 36 / 21 | 28 / 35 / 20 | 0.0017 / 0.0039 / 0.0797 | 0.0122 m |
| 10/9 | 36 / 36 / 30 | 28 / 35 / 29 | 0.0015 / 0.0075 / 0.0819 | 0.0123 m |
| 1/3 | 36 / 36 / 36 | 30 / 34 / 35 | 0.0008 / 0.0134 / 0.0826 | 0.0130 m |
| 1/10 | 36 / 36 / 36 | 29 / 34 / 35 | 0.0007 / 0.0151 / 0.0828 | not run |

(Gap without any fading: 0.0121 m.) With kappa_f = 10/3 the fifteen cases
that fail on 10-m nodes are all those with supercritical flow: there
r = 1.7 and w = 0.72, not enough of the fading. With kappa_f = 1/3 (the
fading all on until the cell is about ten times longer than with the weight's
own number) every solve converges, and on long cells the fading's cost is
gone: the gap returns from 0.0200 m to 0.0130 m. It does not help the
Froude-0.95 backwater on 10-m nodes, where the fading must stay on.

## The fading as a floor on the step's own stability quantity (2026-12-04; adopted)

AW, after the derivation: adjust the ramp that leads up to the limit. Built as
the option `_fade_fit = ("floor", mu)`, off by default. AW, the same day: the
floor is the fading, with mu = 0.1. The option is now `_energy_floor = mu`;
`_inertia_fade` and the other forms of `_fade_fit` are removed from the
solver (last commit with them: a308133), the suite and the scorecard run on
the floor (`floor_scorecard_output.txt`), and the sections above and the
outputs they name are records of the removed forms. Derivation and
tables: `../note-stability-limit/stability-limit.tex`.

The step from the node below to a node damps a departure of the depth where
n(h) = dE/dh + (psi(r) - 1/2) L s > 0 (s = -dS/dh, r = kappa L S / h). Per
node, h* is the greatest depth at which n falls to mu. Above h* nothing is
changed. Below it the specific energy is continued with n = mu,
E(h) = E(h*) - mu (h* - h) + integral from h to h* of (psi - 1/2) L s, as far
as that lies below the specific energy itself. h* depends on the section and
the discharge, not on the depth. On 1,000-m nodes no node of the uniform
Froude-1.3 case has an h*: the option does nothing there.

Output: `fade_floor_output.txt` (FADEFIT=floor:0.1; the 'both' rows).

| | Fading (10, 1) | Floor, mu 0.1 |
|---|---|---|
| One answer, of 36: 1,000 / 100 / 10 m | 36 / 36 / 36 | 36 / 36 / 36 |
| Far < 0.05: 1,000 / 100 / 10 m | 36 / 36 / 35 | 36 / 36 / 36 |
| Largest far error: 1,000 / 100 / 10 m | 0.0363 / 0.0211 / 0.0829 | 0.0331 / 0.0249 / 0.0109 |
| Froude-0.95 backwater, 10 m | 0.0829 | 0.0109 (as with no fading; depths within 3.1e-11 m) |
| Largest error at any node, 10 m | 0.4302 (S_Fr1.28_to_0.45) | 0.5953 (S_Fr1.2_to_2) |

mu 0.05 and 0.3 also give one answer in 36 / 36 / 36. mu 0.1 is a proposal.

Two shapes tried first, which lost solves on 10-m nodes (kept as a record; the
code is not kept):

1. sigma = t^2 (3 - 2 t), t = (F* / Fr^2)^(1/3), with F* from the limit. For
   a fixed F* this is the straight continuation of E. F* depends on the depth
   through r, so the floor was not held: dE/dh was -0.56 where 0.6 was meant
   (uniform Froude 1.3, 10-m nodes). One answer in 17 to 29 of 36 on 10-m
   nodes across eleven settings.
2. The lower envelope of N = E - (psi - 1/2) L S. dN/dh holds a term in
   d(psi)/dh that the step's own derivative does not (it cancels between the
   two nodes of a uniform reach), so N rising is not the condition. One
   answer in 17 / 19 / 25 of 36 for mu 0.05 / 0.1 / 0.3.

Not done: a mobile bed (h* is found again whenever the banks or the widths
change: cost not measured; gap to the base model not measured); a section
with two ranges of depth where n < mu (only the upper is treated; the seven
floodplain cases pass).
