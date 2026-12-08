# Stage 2: the dynamic model against the base models (2026-11-27)

Scripts and their outputs: `steady.py` / `steady_output.txt`; `transient.py` / `transient_output.txt`;
`sand_first_step.py` / `sand_first_step_output.txt`. Rivers and the two independent steady-state calculations:
`tests/test_dynamic_against_base.py` (re-exported by `rivers.py`). Solver at db1a23d unless a line says otherwise. All numbers below are from the
output files.

**Superseded in part, 2026-11-27 (later).** The sections below on the sand failure were written before stage 3
found that the head channel's filling came from the routing of sediment (it stayed in the channel when the water
left it). With the arrival rule changed (eaaa9a9, then AW's rule at 93dd6df) the head channel does not fill and
every step length converges. `steady_output.txt`, `transient_output.txt` and `sand_closing_head_output.txt` here
have been regenerated with the solver at 93dd6df (`steady_output.txt` came out identical); `sand_fine_steps_output.txt`, `storage_sign_output.txt`,
`sand_equilibrium_guess_output.txt`, `sand_first_step_output.txt` and the 'filling' numbers quoted below are from
the solver at db1a23d and describe that system. Current account: `../NOTE-filling-channel.md`.

**2026-11-28.** `steady_output.txt` and `transient_output.txt` regenerated at 5045a44, with sediment at the faces
(`../analysis-face-sections/README.md`). Steady ratios unchanged. Transient, dynamic against finite volume: gravel
4.007 and 4.027 m (doubled; were 1.038 and 1.041), 2.120 and 2.133 m (halved; were 0.485 and 0.486); sand 0.023 m
(doubled; was 0.015), 0.028 m (halved; was 0.029). The numbers under "Measured" below are the earlier ones.

**2026-11-28, later.** Regenerated again at f269b62, with every energy slope a drop of the energy line
(`../analysis-centered-slope/README.md`). Steady ratios unchanged. Transient, dynamic against finite volume: gravel
0.150 and 0.149 m (doubled), 0.130 and 0.081 m (halved); sand 0.074 and 0.075 m (doubled), 0.012 m (halved).

## Measured

**Steady state (both rivers, supply doubled and halved, $\Xi = 1$, $k_n = 8\,\Xi$).**

- The solver's steady slope, width and bank height equal those computed apart from the solver (bankfull; width law
  in balance; channel carrying the supply) to within 1e-9 to 7e-9, at every node, in all 14 runs that started. It
  is bankfull there (bank height / flow depth 1.00000) without being told to be.
- It approaches the base model's steady state as the banks respond faster. Slope, width and depth as ratios to the
  base model's, at the fastest widening tried: gravel 0.99911, 0.99873, 1.00103 (supply doubled) and 0.99973,
  0.99961, 1.00031 (halved); sand 1.00000, 1.00000, 1.00000 for both.
- With slower banks the difference is large for gravel at $\Xi = 1$: 0.91845, 0.88446, 1.10427 at a widening time
  of 1e-4 yr, and 0.56544, 0.41874, 2.00041 at 1e-3 yr (supply doubled). Sand is within 3 % at 1e-2 yr.

**Transient (eight steps of 250 yr, and eighty of 25 yr; $\Xi = 1$, fastest widening).** Three models: the dynamic
solver, the finite-volume base model on backward Euler, and the GRLP / SRLP form (`DiffusionSolver`, BDF2).

- Gravel: the dynamic valley floor is within 1.038 to 1.041 m of the finite-volume bed over 89.30 to 90.57 m of bed
  change (supply doubled), and within 0.485 to 0.486 m over 46.20 to 46.88 m (halved). The two base models differ
  from each other by more: 3.331 and 2.142 m (doubled), 1.814 and 1.179 m (halved).
- Sand at 250-yr steps: within 0.217 m over 24.88 m (doubled) and 0.029 m over 11.75 m (halved); the two base
  models differ by 0.728 and 0.343 m.
- Sand at 25-yr steps, supply halved: within 0.029 m over 12.02 m. Supply doubled: the solver does not converge
  in the first step (below).

(The transient numbers above are from the solver at db1a23d. Before that fix the sand runs at 250-yr steps finished
only by halving their steps, and their difference from the finite-volume model was 0.217 m where it is now
0.015 m.)

## The sand failure: two causes, one fixed (2026-11-27)

**1. Fast banks made the width equation a constraint that Newton's steps left. Fixed (db1a23d).**

- Where: the head node, the first step; at every step length longer than about the widening time (sweep of the
  widening time with the old solver: 1,000 yr converged at 25-yr steps, 10 yr needed 12.5-yr steps, 1 yr needed
  0.2 yr, 0.01 yr needed 0.006 yr). With the width frozen the same step converged at once, in 6 iterations.
- Mechanism: with banks far faster than the step the bank stress sits a hair above its threshold (0.5 % at a
  widening time of 0.01 yr), so the width equation tolerates only a hair's change of stress. A Newton step that
  moves bed, depth and width together leaves it by an amount that grows as the square of the step, and the line
  search, which watches the largest residual, then accepts only slivers of each step
  (`sand_first_step_output.txt`, from the old solver: the width residual grows from 1e-12 to 1.76e-03 at one
  ten-thousandth of the step).
- Fix: the width equation of a cell involves that cell alone, so the solver now solves it exactly, one scalar
  root per cell, at every trial state, and eliminates it from the Newton system.
- Measured: sand, supply doubled, 250-yr steps: 31 of 70 solves failed before; 8 solves, none failed, at most 6
  iterations now. Sand, supply halved, 25-yr steps: no convergence before; 20 steps, none halved, now. The steady
  states still match the independent calculation to 7e-9 (`steady_output.txt`).
  `tests/test_dynamic_against_base.py::test_fast_banks_do_not_shorten_the_step` fails on the old solver in both
  sand cases.

**2. With the supply doubled, the channel at the head fills. Not a fault of sand; this is stage 3.**
`sand_closing_head.py` / `sand_closing_head_output.txt` (solver at db1a23d).

- Step length: the run converges at steps of 1,000, 250, 100 and 50 yr and at 0.1 yr, and fails at 25, 5 and
  1 yr. The lowest bank height over flow depth after the first step falls as the step shortens (0.975, 0.948,
  0.915, 0.868 at 1,000 to 50 yr), and at 0.1-yr steps it falls step by step (0.921, 0.885, 0.854, ... 0.720 after
  eight): the channel at the head is filling, on a time scale of years.
- Stronger exchange cures it: at 25-yr steps $\Xi$ = 3, 10 and 30 converge with the channel near bankfull
  (0.950, 0.985 and 0.995 after the first step); $\Xi$ = 1 does not.
- Longer cells cure it: 10-km and 40-km cells converge at 25-yr steps; 2-km cells do not.
- In the failing step the iteration settles between two states a millimeter apart in depth whose Newton steps are
  equal and opposite and grow without limit: a point where the Jacobian is singular, as at the fold of a
  positive feedback, with no kink near it (all three head cells overbank and above the bank threshold).

So on this river full exchange is not fast: the exchange a cell can make scales with its length over the channel's
width (2 km over 2.4 to 6 km), and a doubled sand supply fills the head channel before the floodplain receives its
share. That is the filling channel of `analysis-weak-exchange/`, met here at $\Xi = 1$.

**AW's first guess, tried (2026-11-27).** "Sand-bed channels are generally very dynamic. If you need a first
guess, a good first guess is generally whatever the next equilibrium is." `sand_equilibrium_guess.py`: the first
guess of the step is taken from the solution of a longer step, which lies near the next equilibrium (bank height
over flow depth 0.949 to 0.960 at 256 to 400 yr), and stepped down. The steps of 64 to 100 yr converge from it in
4 iterations; the next ones, 16 to 25 yr, fail from it too, each stalling at the same state (bank height over flow
depth 0.794 to 0.798). So the failure in this window is not a poor first guess: the branch on which the channel
stays open ends between 25 and 50 yr, and a shorter step ends with the head channel closed, a state the solver has
no equation for until stage 3. The guess is not added to the solver, since it changed no outcome here; it is the
natural first guess for stage 3's step control once the closed state exists.

**The filling is in the equations, not in the stepping (AW's question, 2026-11-27).**
`sand_fine_steps_output.txt`, `storage_sign_output.txt`.

- Two step lengths give the same path: at 1 yr the head channel's bank height is 1.290 m (steps of 0.1 yr) and
  1.309 m (0.2 yr), down from 4.895 m, its width 4,553 m from 2,430 m, and its floodplain has risen 0.048 m. Both
  runs stop near 1.3 to 1.4 yr, with the bank height at 0.42 to 0.53 of the flow depth and falling. No run gets
  through the closure, so the reopening has not been seen: the long-step runs end with an open channel
  (bank height over flow depth 0.868 at 50 yr, 0.989 at 1,600 yr; width 6,370 m), which does not show that the
  short-step path arrives there.
- Why it fills (`storage_sign.py`): with fast banks on this river the solver's first correction for a surplus of
  sediment at the head is to *lower* the bed when the step is short (-436 m at 1e-4 yr, -15.1 m at 0.05 yr, for
  surpluses of 7e-05 and 3.5e-02 m), and to raise it by meters with about 2,400 m of widening when it is longer
  (+4.99 m at 0.1 yr). The sign turns between 0.05 and 0.1 yr. So a rise of the bed widens the channel, and the
  strip of floodplain that the widening takes hands the channel about as much sediment as the rise stored, or
  more. With slow banks (widening time 100 yr) the correction is the plain one (5.75e-04 m for 7e-05 m, the
  surplus over the channel's share of the valley), and on the gravel river it is plain at every step length.
- The same feedback is why steps shorter than about 0.05 yr fail at once on this river: backward Euler has no
  sensible short step when stored sediment falls as the bed rises.

**Correction to an earlier entry.** I wrote that the reading "widening feeds aggradation where the water surface
does not follow the bed" had been tested and withdrawn. That test (`sand_backwater_length.py`) ran on the old
solver, in which the stiff width equation (cause 1) made every fast-bank sand case fail, so it could not tell the
two apart. With the fixed solver the picture is as above: the feedback is there with fast banks on the sand river
and absent with slow banks or on gravel; long cells converge at 25-yr steps but are still near-singular at very
short ones. How much the backwater length matters is not settled.

**Still set aside:** `one_sided_partials.patch` (derivatives taken on one side of the bankfull kink). Not shown
to change any outcome; to be looked at again in stage 3, where the bankfull state matters most.

## Not done in stage 2

- Field values of $\Xi$ in a transient: aggradation at weak exchange is stage 3.
- The decision on the default $k_n = 8\,\Xi$ (D3): the steady-state numbers above are what bears on it.
