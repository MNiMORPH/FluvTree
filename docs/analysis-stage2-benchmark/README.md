# Stage 2: the dynamic model against the base models (2026-11-27)

Scripts and their outputs: `steady.py` / `steady_output.txt`; `transient.py` / `transient_output.txt`;
`sand_first_step.py` / `sand_first_step_output.txt`. Rivers and the two independent steady-state calculations:
`tests/test_dynamic_against_base.py` (re-exported by `rivers.py`). Solver at ac59b39. All numbers below are from the
output files.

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
- **Sand at 25-yr steps: the dynamic solver does not converge in the first step**, for either change of supply.

## The sand failure: what was found

- It is at the head node, in the first step, and at any step length tried down to 0.006 yr; with and without
  narrowing; for a doubling and a halving. The 250-yr runs finish only through repeated halving of the step (31 of
  70 solves failed in one of them).
- `sand_first_step_output.txt`: for a step of 0.1 yr the first Newton step answers an imbalance of 6.96e-02 m with
  3.993 m of thalweg, -3.408 m of flow depth and 1,894 m of width at the head (the channel is 2,411 m wide). The
  gravel river's first step for a like imbalance (7.72e-02 m) is 0.1254 m, -0.02187 m and 4.401 m.
- Along that step the width equation's residual grows at once (1.76e-03 at one ten-thousandth of the step), which
  the linear model says it should not.
- One cause of that mismatch was found and is not the whole of it: the derivatives with respect to depth and to
  bank height are taken on opposite sides of the bankfull kink ($h = H$), where a river in full exchange sits
  (relative error 1.0 in one Jacobian column against a one-sided difference). Taking both on the cell's own side
  (`one_sided_partials.patch`) cut the mismatch about sevenfold (2.54e-04) and did not make any failing case
  converge, so it is not applied.

## Reading (hypothesis; the arithmetic is mine and was not run)

The sand river's backwater length (depth over slope, about 33 km) is many cells; the gravel river's (about 120 m)
is a fraction of one. So when the sand bed rises in one cell the water surface hardly moves and the flow shoals.
The stress rises, the banks retreat at once (fast widening), and the strip of floodplain that becomes channel hands
its sediment to the channel. For a channel held at its bank threshold the width goes as depth to the power -7/6,
which makes the sediment released by widening about (7/6)(H/h) times what the rise of the bed stores: more than
it stores, at bankfull. If that is right, the near-singular first step is the equations' own feedback (aggradation
widens the channel, and the widening feeds the aggradation), not an error of assembly, and it should weaken with
slower widening, a shorter backwater length, or a longer cell. None of that has been tested.

## Not done in stage 2

- Field values of $\Xi$ in a transient: aggradation at weak exchange is stage 3.
- The decision on the default $k_n = 8\,\Xi$ (D3): the steady-state numbers above are what bears on it.
