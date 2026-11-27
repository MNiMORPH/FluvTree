# A channel that fills: what the sand benchmark showed, and what it means for the build

Written 2026-11-27 at AW's request ("please document this in a useful way"). It gathers what stage 2 of
`PLAN-dynamic-width-build.md` found on the sand river, in the order a reader needs it. The working record, with
every script and output, is `analysis-stage2-benchmark/README.md`; numbers here are from those output files, and
each is given with its file. Solver: `EvolvingChannelSolver` at db1a23d, branch `feature/dynamic-width`.

## 1. In brief

- The dynamic model returns to GRLP and SRLP wherever the channel stays open: at steady state on both rivers, and
  in transients, to within centimeters to a meter over tens of meters of bed change.
- One fault of the solver was found and fixed: banks that respond far faster than the time step.
- One behavior of the equations was found and is not a fault: when the sand supply doubles, the channel at the
  head of the reach widens, shallows and fills within about a year and a half. Every run that still fails, on
  sand and on gravel, fails where a channel fills. That is the subject of stage 3.
- Whether a filled channel should come back can be decided by a calculation with no new parameter (Sect. 6).

## 2. The setting

| | Gravel river | Sand river |
|---|---|---|
| Grain size | 30 mm | 0.5 mm |
| Discharge | 100 m³/s | 12,000 m³/s |
| Initial slope | 0.005 | 1.5e-4 |
| Valley width | 500 m | 20 km |
| Self-formed channel | 103.7 m wide, 0.588 m deep | 2,429.7 m wide, 4.895 m deep |
| Cells | 101 of 1 km | 101 of 2 km |

Both start at equilibrium. The supply at the head is then doubled or halved. Unless noted: full exchange
($\Xi = 1$), the narrowing default ($k_n = 8\,\Xi$), and banks that respond in a millionth of a year, which is the
limit in which the dynamic model should return to the base models.

## 3. What works

**Steady state** (`steady_output.txt`). The slope, width and bank height that the solver settles at equal those
computed apart from the solver, from the width law and the transport law alone, to within 1e-9 to 7e-9 at every
node, in all 14 runs. The channel ends bankfull without being told to. As the banks respond faster these close on
the base model's steady state:

| River, supply | Slope / base | Width / base | Depth / base |
|---|---|---|---|
| Gravel, doubled | 0.99911 | 0.99873 | 1.00103 |
| Gravel, halved | 0.99973 | 0.99961 | 1.00031 |
| Sand, doubled | 1.00000 | 1.00000 | 1.00000 |
| Sand, halved | 1.00000 | 1.00000 | 1.00000 |

**Transients** (`transient_output.txt`): the dynamic valley floor against the finite-volume base model, with the
difference between the two base models (finite volume, and the GRLP / SRLP form) beside it.

| River, supply, step | Bed change | Dynamic against base | The two base models against each other |
|---|---|---|---|
| Gravel, doubled, 25 yr | 90.57 m | 1.041 m | 2.142 m |
| Gravel, halved, 25 yr | 46.88 m | 0.486 m | 1.179 m |
| Sand, doubled, 250 yr | 24.88 m | 0.015 m | 0.728 m |
| Sand, halved, 25 yr | 12.02 m | 0.029 m | 0.107 m |
| Sand, doubled, 25 yr | | does not converge (Sect. 5) | |

## 4. The fault that was fixed: fast banks

**Symptom.** On the sand river the solver could take no step much longer than the widening time. With the old
solver a widening time of 10 yr needed steps of 12.5 yr, 1 yr needed 0.2 yr, and 0.01 yr needed 0.006 yr. With the
width frozen the same step converged at once.

**Cause.** When banks respond far faster than the step, the bank stress sits a hair above its threshold (0.5 % in
one failing case), so the width equation tolerates only a hair's change in stress. The solver corrected bed, depth
and width together. Each correction left the width equation by an amount that grows as the square of the
correction, and the search then accepted only slivers of each correction.

**Fix** (db1a23d). The width equation of a cell involves that cell alone. The solver now solves it exactly, cell
by cell, at every trial state, and its main iteration corrects only bed and depth. The width is still solved with
the rest of the state, never a step behind.

**Effect.** Sand, supply doubled, steps of 250 yr: 31 of 70 solves failed before; none of 8 fails now, with at
most 6 iterations each. Sand, supply halved, steps of 25 yr: no convergence before; 20 steps now, none shortened.
A regression test (`test_fast_banks_do_not_shorten_the_step`) fails on the old solver in both sand cases.

## 5. The behavior that remains: the head channel fills

**What happens** (`sand_fine_steps_output.txt`, and a second run at 0.2-yr steps recorded in the README). One year
after the sand supply doubles, at the head of the reach:

| | At the start | After 1 yr, steps of 0.1 yr | After 1 yr, steps of 0.2 yr |
|---|---|---|---|
| Bank height | 4.895 m | 1.290 m | 1.309 m |
| Bank height / flow depth | 1.0000 | 0.6609 | 0.6660 |
| Channel width | 2,430 m | 4,553 m | |
| Floodplain elevation | 30.300 m | 30.348 m | 30.346 m |

The channel widens, shallows and fills while its floodplain rises by 5 cm. Two step lengths give the same path,
so this is in the equations and not in the stepping. Both runs stop near 1.3 to 1.4 yr with the channel about half
full and still filling.

**Why** (`storage_sign_output.txt`). The solver's first correction for a small surplus of sediment at the head
shows the mechanism:

| Case | Correction to the bed |
|---|---|
| Gravel river, fast banks | a rise, in proportion to the surplus, at every step length |
| Sand river, slow banks (widening time 100 yr) | a rise, in proportion (5.75e-04 m for a surplus of 7e-05 m) |
| Sand river, fast banks, step of 0.1 yr | a rise of 4.99 m with about 2,400 m of widening, for a surplus of 0.07 m |
| Sand river, fast banks, step of 0.05 yr | a fall of 15.1 m, for a surplus of 0.035 m |

On this river with fast banks, a rise of the bed shoals the flow; the stress rises; the banks retreat at once; and
the strip of floodplain that the widening takes puts about as much sediment into the channel as the rise stored,
or more. A surplus therefore cannot be absorbed by raising the bed. Aggradation widens the channel, and the
widening feeds the aggradation.

**Where the solver fails because of it** (`sand_closing_head_output.txt`, `sand_equilibrium_guess_output.txt`).

| Step length | Sand, supply doubled |
|---|---|
| 50 yr and longer | converges; the step ends with an open channel near bankfull (bank height / flow depth 0.868 after 50 yr, 0.989 after 1,600 yr, width 6,370 m) |
| 1 to 25 yr | fails: the step would end with the head channel closed, a state the solver has no equation for |
| 0.1 and 0.2 yr | converges and follows the filling, until about 1.4 yr |
| 0.05 yr and shorter | fails at once: with the sign of Sect. 5's table reversed, a short implicit step has no sensible answer |

A better first guess does not rescue the middle rows. Starting each step from the solution of a longer one, which
lies near the next equilibrium (AW's suggestion), converges in 4 or 5 iterations down to steps of 64 yr and fails
at 16 to 25 yr, each time at the same state (bank height / flow depth 0.794 to 0.798).

**What cures it, short of stage 3.** Stronger exchange ($\Xi$ of 3, 10 or 30 at 25-yr steps); longer cells (10 km
or 40 km in place of 2 km); slower banks. The first two say the same thing: what a cell can hand to its floodplain
scales with its length over the channel's width, here 2 km over 2.4 to 6 km. On this grid $\Xi = 1$ is not fast
exchange.

**What is not known.**

1. Whether the channel reopens after it fills. No run passes through the closure. The long-step runs end with an
   open channel, which does not show that the short-step path arrives there.
2. How much the feedback depends on the backwater length (depth over slope: about 33 km on the sand river, about
   120 m on the gravel river). A test that seemed to rule it out ran on the solver before the fix of Sect. 4 and
   could not tell the two causes apart.
3. Whether a real sand-bed river's banks respond fast enough for this. The instant response is the limit chosen to
   recover SRLP. As a hypothesis: the model's behavior resembles an aggrading sand-bed river that widens,
   shallows and loses its channel.

## 6. Does the equilibrium have a channel?

AW's question, 2026-11-27: if equilibrium is a useful assumption, "would it be clear in a calculation if the
equilibrium just happens to be that the channel doesn't exist?" It is, by two tests that need no new parameter.

1. **The banks cannot hold a channel.** Widening and narrowing balance at no width wider than twice the depth.
   The solver computes this at the start of a run and refuses to start (it states the $k_w$ and $k_n$ that would
   work).
2. **No channel could move the sediment.** Even a channel of 2:1 carrying the whole discharge is below the
   threshold of motion at the slope available. This is the lake of `DESIGN-evolving-channel.md`, hole 8. For
   sand, which has no threshold of motion, this test never fails.

If neither holds, the equilibrium has a channel, and the same calculation gives its width, depth and slope
(`dynamic_steady` in `tests/test_dynamic_against_base.py`).

For the sand head cell a channel exists at equilibrium (about 6,370 m wide and bankfull). Its closure, if the
short-step path is right, is a transient on the way there.

**Use in stage 3 (agreed with AW, 2026-11-27).** A closed cell whose equilibrium has a channel may reopen; one
whose equilibrium has none stays closed.

## 7. What a user should take from this now

- With fast banks and a short reach of the grid per channel width, a large rise in sand supply will stop the
  solver at steps of 1 to 25 yr. Steps of 50 yr or more run, and give the base model's answer.
- "$\Xi = 1$ returns GRLP" holds where a cell is long against its channel's width. It is a statement about the
  grid as well as about the river.
- Gravel is not affected at full exchange. At weak exchange it meets the same filling channel
  (`analysis-weak-exchange/`).

## 8. What stage 3 does about it

In order (replacing the list under stage 3 in the plan):

0. **A short check first.** Follow the sand head cell at 0.1-yr steps to the moment the solver stops, and see
   what state it is in. If the bank height has reached its one-grain floor, step 1 is the right remedy. If it
   stops for another reason, that reason comes first.
1. **The closed state.** A filled cell is the notch: one grain deep and two grains wide, the rest of the valley
   one surface. It has its own equation in the solve, so that a step can end there.
2. **Crossing the closure.** For each step the solver chooses which cells end closed, solves with those held at
   the notch, and checks the choice. The equilibrium of Sect. 6 is the first guess for the cells that stay open.
3. **The equilibrium test** of Sect. 6, in place, deciding which closed cells may reopen. The reopening itself
   (growth from the notch at 2:1) is stage 5.
4. **The cases that fail today:** gravel at weak exchange with the supply doubled and five-fold; the sand head
   channel at $\Xi = 1$ with the supply doubled at steps of 1 to 25 yr. The sand case is also the first run that
   can show whether the channel comes back.

## 9. To reproduce

From `docs/analysis-stage2-benchmark/`, with `/home/awickert/anaconda3/bin/python`:

| Script | Shows | Run time |
|---|---|---|
| `steady.py` | Sect. 3, steady state | about a minute |
| `transient.py` | Sect. 3, transients (the failing sand case stops at a 60-s budget) | a few minutes |
| `sand_closing_head.py` | Sect. 5, step length, exchange, cell length | a few minutes |
| `sand_fine_steps.py` | Sect. 5, the filling at short steps | a few minutes |
| `storage_sign.py` | Sect. 5, the sign of the bed's correction | seconds |
| `sand_equilibrium_guess.py` | Sect. 5, the first guess | seconds |

Tests: `tests/test_dynamic_against_base.py` (9 tests), in the suite of 215.
