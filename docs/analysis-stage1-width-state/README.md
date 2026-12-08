# Stage 1: the channel width as a state (2026-11-27)

`stage1.py`, output in `stage1_output.txt`. The solver is `EvolvingChannelSolver` at a1c24be; the tests are in
`tests/test_evolving_channel.py` and `tests/test_dynamic_guard.py`.

- The widths at which the solver starts (part B) are those of the single-cell trial
  (`analysis-width-law-single-cell/`), found there by a different script: 0.96642, 0.99536, 0.99833, 0.99895,
  0.99988 and 0.28142 of the closure's width.
- A channel at the width law's equilibrium carries more than the closure's load, because it is narrower: 1.00735
  times at the Fraser's $\Xi$ with fast widening, 1.15198 times at $\Xi = 1$.
- At $\Xi = 1$ the dynamic model approaches the base model as widening gets faster (part A): the largest difference
  of the valley floor falls from 24.408 m to 0.944 m of 89.3 m of bed change (supply doubled), and from 7.454 m to
  0.514 m of 46.2 m (supply halved; smallest, 0.262 m, at $k_w$ = 0.01). The remainder is the difference that the
  two-store solver had from the base model before the width was a state.
- Each step converges in 3 to 13 Newton iterations, with no step halved.

Each test was shown to fail under a deliberate break of the code it tests: the widening rate halved; the cut-off
below threshold removed; the old store taken at the new width; a start at the closure's width; the default of
$k_n$ changed; the factor $h/H$ removed; the equilibrium relation called in a run.
