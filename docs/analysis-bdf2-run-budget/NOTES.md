# Sediment budget over a run under BDF2

STATUS: COMPLETE (2026-12-20). No sediment is lost; nothing in the solver changed.

Question, from the handoff issue log of 2026-11-27: a research runner found the budget of a run off by 1.1e-3
(relative) with BDF2 against 7.1e-13 with backward Euler, "so BDF2 bookkeeping of sources deserves a check".

Measurement (`run_budget.py`, output in `run_budget.out`; branch feature/backwater-consolidated at eda63b3):
`DiffusionSolver`, width modes capped and valley, a 100-km sand reach with twice its equilibrium supply and a
uniform source of 1e-4 m/yr, 200 steps of 5 yr.

- Each step closes with its own time weights (`DiffusionSolver.step_weights`), sources included: worst relative
  residual 1.25e-12 (capped) and 2.15e-11 (valley) under BDF2, the same size as under backward Euler.
- The plain budget of the run, V_N - V_0 against the summed end-of-step fluxes and sources, is off by -4.442e-03
  (capped) and -1.830e-03 (valley) under BDF2, and by 1e-13 to 3e-12 under backward Euler.
- The weights predict that difference exactly: plain error plus prediction is -1.43e-13 (capped) and -2.64e-12
  (valley).

So the runner's 1.1e-3 is the plain budget read on a BDF2 run. At a constant step it is half the difference
between the last and the first step's change in storage: BDF2 balances (3/2) D_k - (1/2) D_{k-1} against the
end-of-step flux, not D_k. A budget kept from outside should use the weights, as the `step_weights` docstring
says.

Not measured here: the `FiniteVolumeSolver` (it exposes no step weights), variable steps, a network.
