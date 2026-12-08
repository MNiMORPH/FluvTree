STATUS: COMPLETE

# Scaled depth eta = h / h_ref as the Newton unknown: working notes

Branch `feature/scaled-depth` (worktree `~/models/FluvTree-scaled-depth`), from 2726f1f
(+ 25afcb1). REPORT.md beside this file is the literature check (left as it is).

## What now exists (Stage 1)

`EvolvingChannelSolver._depth_scale()` (new) gives h_ref of every node; `_flow_only` and
`_newton` take Newton's iteration in eta = h / h_ref: the matrix factored is the Jacobian
with its depth columns times h_ref, the trial state is eta + damp d_eta, h = h_ref eta,
and the positivity test reads eta. No switch, nothing new stored on the solver: h_ref is
computed at the start of each solve from what stands on the network then.

## Design choices (each a PROPOSAL for AW)

- h_ref = the normal depth of a wide channel, (Q / (K w_ref S_ref^(1/2)))^(3/5) (AW,
  relayed 2026-12-05: "Normalizing by the normal flow depth seems clever"). First built
  as h_0 (Q / Q_0)^(3/5), h_0 = 1 m, Q_0 the network's largest discharge; replaced.
- K: the closure's resistance coefficient (`self._K`), R = h (wide).
- w_ref: the channel width b at the start of the solve.
- S_ref: the slope of the floodplain surface z_f over the reach below (to base level at
  the outlet), at the start of the solve, at least 1e-9: the slope the initial channel
  already uses (`_read_initial_channel`), so no new floor value. The floodplain rather
  than the thalweg because it does not reverse at a pool or a newly formed channel.
- Held through a solve (not through a step: each part's solve takes them anew). They
  are read from the state at the start of a solve and kept in a local variable, not on
  the solver, so the rule "nothing stored between steps" holds; they add no term to the
  Jacobian.
- h_ref rounded to the nearest power of two. Then h / h_ref and h_ref eta are exact
  and the whole suite is equal to the bit (below). Cost: eta = 1 is normal flow only
  to within a factor 2^(1/2); measured eta at the solution 0.45 to 1.51 where h / h_n
  is 0.55 to 1.22. Without the rounding: results move by up to 1.2e-8 m (f = 1e-3,
  measured with the Q-ratio h_ref, `rounding_check.py`), within the tolerance 1e-6 m.
- Where Q = 0: h_ref = 1 (the row there is the limit h = 0).
- Columns only; no row scaling (measurements below).

## Prediction, then measurement

A change of variable with h_ref held through the solve is linear; Newton's method is
affine-invariant, and the residuals, hence the line search and the convergence test,
do not change. LU with partial pivoting picks the same pivots under column scaling.
Expectation: the condition number in the variable solved falls; iterations, parts and
results do not change. Measured: so.

`scaled_depth_check.py` (network of the previous agent's zero_discharge_check.py:
gravel, tributaries of 100 m3/s, 20 km each, steps of 20 yr; tributary 1 at f of its
discharge for four steps). Modes: h (the iteration before this work, by monkeypatch),
eta, log (h <- h exp(damp d ln h), positive by construction), solver (the solver as it
stands). Outputs `before_{solver,h,eta,log}_output.txt` (round 1, four modes run at
once, so seconds are comparable only within the round; eta there is the Q-ratio h_ref)
and `after_{h,solver}_output.txt` (final source, two at once).

First step off (after_h / after_solver; cond_solved: the matrix Newton factors):

    f      parts  iters(h)  cond in h   cond in eta  seconds h / eta  min h trib [m]
    1        1       2      6.337e+02   3.169e+02     0.08 / 0.03      0.589
    1e-3    18     720      4.132e+06   4.606e+05    12.56 / 12.75     8.31e-3
    1e-6    30    1514      2.629e+08   4.640e+05    18.24 / 18.37     1.32e-4
    1e-9    31    1626      1.659e+10   4.640e+05    59.62 / 58.66     2.09e-6

Parts, Newton iterations of the last part, depths and final thalweg equal in the two
modes (printed to 1e-9 m); step_diff (step in h against h_ref times step in eta) 1e-15.
The condition number in eta no longer depends on f; 4.6e5 is about the value the
previous agent found at f = 0 (3.6e5): the rest of the system.

Rows too, at the state after the first step off, f = 1e-9 (eta with the Q-ratio
h_ref): columns only 3.6e5; with energy rows divided by h_ref 2.6e10 (worse); with
every row divided by its largest entry 1.5e3. Neither changes the step (row scaling of
the linear solve alone) and dividing the residual itself would change what tol means;
no row scaling built.

Log depth (round 1): parts 22, 17, 17 at f = 1e-3, 1e-6, 1e-9 (h: 18, 30, 31);
iterations summed 777, 784, 751 (h: 720, 1514, 1626); seconds 36.5, 35.8, 56.7 (h:
17.8, 26.7, 47.6, same round); cond in ln h 3.4e5 to 3.5e5. It is a nonlinear change of
variable, so it does change the iteration: fewer parts at the smallest discharges,
more at 1e-3, and slower in every case. Not clearly better; eta built.

## Why the first step at small discharge takes many parts (found, not fixed)

`part_failure_check.py` (outputs `part_failure_check_f*_output.txt`): parts of the first
step after the change: f = 0.5: 20, 0.1: 32, 1e-3: 18, 1e-6: (30), 1e-9: 31, 0: 18. The
many parts are not a small-discharge effect: halving one tributary takes 20. At f = 1e-9,
27 solves end at max_iter = 50 with the largest residual stalled at 4.96 m whatever the
length of the part (6.3e8 s down to 37.6 s).

`stall_row_check.py`: in the whole step the largest residual is the bed balance of the
last node of tributary 0 (16.6 m; the trunk lost half its water); in a part of 37.6 s
(`stall_row_check_f1e-9_part37s_output.txt`) it is the energy row of tributary 1, node
18 (5.0 m): the upper seven nodes reach 2e-6 m in nine iterations, the lower twelve stay
ponded at 0.04 to 0.56 m, and the line search accepts damping of 1e-6 to 1e-4. A node far
above its normal depth at a tiny discharge has a friction slope near zero and a Newton
step many times its depth; S_f ~ eta^(-10/3) is as steep in eta as in h, so eta cannot
help. The flow alone over the fixed bed stalls the same way at f = 1e-9 (largest
residual 4.89 m, rows 35 to 38) and converges at 1e-6.

`start_value_check.py` (`start_value_check_output.txt`): the same first step, starting
from h (Q_new / Q_old)^(3/5) (what carrying eta across the change would give) instead
of the last depth: parts 20/20 (f = 0.5), 32/32 (0.1), 18/20 (1e-3), 30/19 (1e-6),
31/19 (1e-9). Beds differ by up to 8.0e-3 m (floodplain) and widths by 0.30 m at f =
1e-6: the time-step error of a step taken in other parts.

## Ordinary discharge unchanged

- Whole suite: `suite_dump_plugin.py` records thalweg, floodplain, width and depth after
  every `evolve` and `solve_flow` in every test; run on a clean export of 25afcb1 and on
  the worktree; `compare_suite_dumps.py` -> `compare_suite_dumps_output.txt`: 1582 of
  1582 matched records equal to the bit (5 more after: the new tests).
- Mobile-bed runs (`mobile_runs.py`, gravel and sand at twice the supply, sand Y):
  `mobile_runs_compare_output.txt`: equal to the bit, 20, 22, 13 parts as before.
- Golden: `golden_output.txt`, 50 passed. Full suite: 601 passed (595 + 6 new).
- Commands: `PYTHONPATH=docs/analysis-scaled-depth PYTEST_ADDOPTS="-p suite_dump_plugin"
  SCALED_DEPTH_DUMP=<dir> python tests/run_tests.py all` in each tree, then
  `python docs/analysis-scaled-depth/compare_suite_dumps.py <before> <after>`;
  `PYTHONPATH=<src>:<tests> python docs/analysis-scaled-depth/mobile_runs.py write|compare`.

## Tests (`tests/test_scaled_depth.py`, in the "dynamic" subset)

Run against the source of 25afcb1 (the test file copied into a clean export; the
repository's conftest puts its own `src` first, so PYTHONPATH alone does not switch
sources): 5 of 6 fail (no `_depth_scale`; cond ratio 63 for f = 1e-3 -> 1e-6, flow
alone 1.4e3 -> 8.9e4, coupled 1.7e4 -> 1.1e6). The sixth (results at ordinary discharge
equal to stored values to the bit) is a guard and passes there by construction; with
h_ref not rounded to a power of two it fails, as does the h_ref test.

## Stage 2: assessment (not built)

h = h_ref eta, Q = K w_ref S_ref^(1/2) h_ref^(5/3), wide channel (R = h), a = w_ref / b.

| term | in eta | regular at Q -> 0? | functions |
|---|---|---|---|
| conveyance K_c = K b h^(5/3) | K b h_ref^(5/3) eta^(5/3) | carries h_ref^(5/3); cancels in ratios | `_flow` |
| friction slope (Q / K_c)^2 | S_ref a^2 eta^(-10/3) (R = A/P: times (1 + 2 h_ref eta / b)^(4/3)) | yes, Q cancels | `_section`, `_floor_raw` |
| velocity Q / (b h) | K S_ref^(1/2) a h_ref^(2/3) / eta | yes, -> 0 as Q^(2/5) | `_section`, `solve_flow` |
| velocity head alpha u^2 / 2g | (alpha K^2 S_ref a^2 / 2g) h_ref^(4/3) eta^(-2) | yes, -> 0 | `_section`, `_floor_raw` |
| specific energy, energy row | h_ref (eta + c h_ref^(1/3) eta^(-2)); row: drop of z_t + E - L S_ref a^2 eta^(-10/3) | yes; at Q = 0 the row is normal flow in eta on the bed's drop, which has no root where the bed rises (a pool): the h = 0 row must stay there | `_system`, `_energy_rows`, `_energy_atoms` |
| critical depth (start value at return) | hc / h_ref ~ h_ref^(1/9) | yes -> 0; with eta carried, no restart from hc is needed | `_take_state`, `_floor_table` |
| fitted weight, r = L kappa S_f / h | L kappa S_ref a^2 eta^(-13/3) / h_ref | no: r -> infinity, a limit of psi | `_fitted_weight`, `_fitted_outlet`, the steps in `_system` |
| exchange per unit depth Xi Qc (h - Hp) / (b h) | Xi (Qc / b)(1 - Hp / (h_ref eta)) | no: Hp / h_ref -> infinity, times Qc -> 0 (product, closure-specific) | `_section` |
| relaxation rate Xi Qc / (b h) | Xi Qc / (b h_ref eta) | no, same | `_section` |
| Rouse layer, Hp / h | Hp / (h_ref eta) | no: limit, load above banks 0 | `_section`, closure `load_above` |
| face depth (Q = K_face S^(1/2)) | eta at the face over the face's h_ref | yes | `_face_depth`, `_faces` |
| face sediment ratio below a dry cell | 0/0 | no: limit stays | `_faces` |

The bank height Hp does not scale with discharge, so every ratio of Hp to depth stays
singular: those limit sites (exchange, relaxation, Rouse, the fitted weight, the face
below a dry cell) remain in Stage 2. The hydraulic sites (S_f, u, head, E, the restart
from critical depth) would become regular. Size: about 150 to 300 lines across `_flow`,
`_section`, `_floor_raw`, `_floor_table`, `_face_depth`, `_faces`, `_energy_rows`,
`_system`, `_take_state`, `_fitted_weight`, with the finite-difference partials taken in
eta; and if eta became the state, the field `h` on the network (STATE ON THE NETWORK).

Measured problem Stage 1 leaves: the stall of a node left far above its normal depth
after a fall of discharge (above). Stage 2's formulas do not cure it (eta^(-10/3) is as
steep); carrying eta across the change of discharge does, at f = 1e-6 and 1e-9 (31 -> 19
parts), and that needs only the start value h (Q_new / Q_old)^(3/5) where the discharge
changed. The remaining ~19 parts are the junction's change of discharge (FRAME, found
(3)), present at f = 0.5.
