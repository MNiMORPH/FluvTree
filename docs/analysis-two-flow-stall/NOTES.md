# Why two flows stall in evolve on the light Y with the base level raised 0.5 m

STATUS: diagnosis in progress (2026-12-07, main session). Scripts here; run each with
`PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight`.

Case: docs/analysis-split-weight/y_test.py (Beaver-like Y, sand, 100-m cells; creek nodes 5 to 9, its
head node 5 supplied at its capacity), flow_parts="two", psi 1/2, no floor, base level +0.5 m.

Measured:
1. `diag.py`: the first part starts from the old normal-flow depths, exactly at bank top everywhere
   (y = h - H within 2e-16 m); the outlet's energy row carries 0.546 m; Newton reduces it to 0.47 and the
   line search stops; by the fifth halving the creek's last node has phi 2.75 (channel flow upstream).
2. `settle_first.py`: the floodplain columns of the Jacobian are NOT singular at that start (least
   column norm 3.1). Solving the flow alone first (two flows) converges; the creek nodes then sit within
   about 1 cm of bank top. Evolving from there runs to 0.4906 yr and stalls (100 parts).
3. `diag_settled.py`: 205 of 220 solves fail; 187 of them at node 5, the creek's HEAD, in the floodplain's
   energy row, with a residual of about 1.15e-6 m (tol 1e-6) and part lengths near 4e-8 yr; there the
   head's bank is 0.0010 m, depth 0.0331 m, phi 0.970 (97 % of the water over the floodplain), Froude
   0.66 in both parts.
4. `tol_test.py`: the stall is NOT a precision floor: at tol 3e-6 and 1e-5 m it stops at the same time
   (0.4908, 0.4911 yr).
5. `head_fill.py`: the creek's head FILLS under both methods: the divided method runs the year in one
   part and ends with the head's bank at 0.0159 m; two flows bring it to 0.0066 m by 0.375 yr and 0.0010 m
   by 0.4906 yr, where it stops (the channel is not erased: erasure needs a converged part with the bank
   below 0.1 mm).

Interpretation (hypotheses, not yet tested):
- The filling is physical: the head is supplied at its normal-flow capacity, and the raised trunk backs
  water up the creek, which slows the flow and deposits the supply in the head's channel (the filling
  channel of the static-width phase, here with dynamic width).
- Two flows fill it about three times faster than the divided method; why is not known (candidates: more
  water on the floodplain at the head under the two-flow split; the head's split condition).
- The stall is the last millimeter: with the bank at 1 mm the coupled Newton cannot find an improving
  step (candidates: the guard that refuses trial states with the bank upside down; the floodplain row as
  the channel vanishes), so the parts shrink toward zero and the channel is never erased.
Next tests: count the trial states refused by the bank guard near the stall; compare the head's phi and
channel load under the two methods at the same state.
