STATUS: COMPLETE

# The terms with no finite limit at zero discharge (Job A) and the BDF2 restart after a change (Job B)

Brief from the main session, 2026-12-05. Base: 2726f1f (595 tests pass). Baseline
sources exported with `git archive 2726f1f` to the session scratchpad, so that runs
"before" cannot see edits in the worktree.

## Job A: the three terms

### Term 1, S / h in the fitted friction weight

r = kappa L (S_u / h_u + S_d / h_d) / 2. Posed in the inverse variable
rho = 1 / r = (lam_u lam_d / (lam_u + lam_d)) / (kappa L / 2), lam = h / S at
each node (the decay length over kappa). psi(rho) = 1 / (1 - exp(-1 / rho)) - rho
is regular at rho = 0 (psi = 1, d psi / d rho = -1; the exponential and all its
derivatives vanish there). The Jacobian goes through rho: d psi / d x =
psi'(rho) (d rho / d lam) (d lam / d x), d lam = (S dh - h dS) / S^2.

Where (all in `src/fluvtree/solvers/evolving_channel.py`): `_fitted_psi(rho)`
(now a function of rho: series in r = 1/rho above rho = 100 as before, `1 - rho`
below rho = 1/50 where exp(-50) = 1.9e-22 is under the rounding of 1, the exact
form between), `_fitted_pair` (new: rho and the factors c_u, c_d of
d rho = c_u (S_u dh_u - h_u dS_u) + c_d (S_d dh_d - h_d dS_d)), `_fitted_weight`
(returns psi, dpsi/drho, c_u, c_d, lam, S), `_fitted_outlet`, `_junction_below`,
`_junction_rows`, `_faces` (the face that follows the weight), the Jacobians of
`_system` and `_energy_rows`, and `_floor_parts` (the stability floor's own r =
kappa L S / h, now rho = h / (kappa L S), psi = 1/2 where S = 0).

Masks: the `Q == 0` mask in `_fitted_weight` STAYS (lam = 0 at a node with no
discharge). It cannot go: at h = 0 and Q = 0, lam = h / S = h K(h)^2 / Q^2 has no
limit in itself (along h -> 0 at fixed Q it is 0; along Q -> 0 at fixed h it is
infinite, a pond; along the model's own path, depth as Q^(3/5), it is 0 as
Q^(3/5)). The value written is now that last limit (psi = 1), where before it
was S / h = 0, the pond's (psi from r = kappa L S_d / (2 h_d), between 1/2 and
1). It enters only rows that hold depth zero. `_fitted_pair` carries the same
mask as `dry_u` (rho and the factors zero). REMOVED: in `_faces`,
`h_cells = np.where(self._Qn == 0, 1.0, h)` (the depth of a dry cell is no longer
divided by: the factor is c (S dh - h dS), c zero there).

Test changed: `tests/test_mixed_regime_flow.py::test_the_fitted_weight_makes_the_decay_over_a_reach_exact`
now gives `_fitted_psi` rho = 1 / r (the identity it checks is unchanged), adds
the value at rho = 0 (psi 1, slope -1) and points either side of r = 50; the
Jacobian test (`test_jacobian_with_the_fitted_weight`, which zeroes the
derivative of `_fitted_psi` to bite) is unchanged and passes.

### Term 2, Hp / h in the Rouse layer

`_section` passes `load_above` the bank height as a part of the depth no greater
than one, `Hp / max(h, Hp)` (0 where Hp = 0), in place of `Hp / h`. The profile
clips eta to [a, 1] and uses it nowhere else, so where h > 0 this is the same to
the bit (where h >= Hp the same division; where h < Hp, 1 exactly against a clip
to 1). It is bounded where h falls to zero. The channel's own hydraulic radius
and slope are passed as they are (zero with no discharge): the Rouse number is
then without bound, and the profile gives no load above any height above its
base. In `closures/base.py`, `load_above` now gives all of the load (part 1)
where the height is at or below the profile's base, at any Rouse number; before,
where the profile's integral underflowed to zero (a Rouse number without bound,
or above about 1e4-1e5), it gave 0 there. Where the integral is positive the two
are the same to the bit (`above` and `total` are then the same computation).
REMOVED masks: the three `_flowing(dry, ...)` around the Rouse layer (eta 0.5,
slope 1e-3 in place of the dry node's, `top` and `lift` set to 0).

### Term 3, the ratio carried to a face next to a dry cell: STOPPED, left as it is

The rule "law" carries the channel's hydraulic radius and slope to the face
below cell i as x_F = x_i ((x_i + e)/(x_u + e))^(wa/2) ((x_d + e)/(x_i + e))^(wb/2)
(`_face_ratio` "bounded_width", the default: the power form for R and S, the
bounded form for the width alone; e = `_face_log_floor` = 1e-12; wa = wb = 1/2
at kappa 0 without the fitted weight). Two cases next to a dry cell:

(a) cell i dry (no discharge), the cell below wet (a dry tributary's last node
above the junction, or a dry upper part of a segment): x_i = 0, so x_F = 0
exactly, its limit (with u also vanishing, x_F goes as x_i). The intermediate
factor is bounded by the floor, up to (x_d / e)^(wb/2) (about 1e3 to 1e9, no
overflow). Already finite; nothing to change.

(b) cell i wet and the cell above it, u, dry or nearly so (water joining along a
segment, Q rising from f Q to Q between u and i): x_F / x_i ~ (R_i / R_u)^(1/4)
grows without bound as R_u falls (as Q_u^(3/5)). This is not an intermediate:
the face's carried hydraulic radius, and so its load, has no finite limit in
this form. `term3_check.py`, `term3_check_output.txt` (gravel reach of
`tests/test_evolving_channel.py`, face below node 5, nodes above at f Q):

    f       R_face/R_i  Qc_face/Qc_i  (floor 1e-12)   (floor 1e-24)
    1       1.02        0.978                          0.978
    1e-3    2.82        42.7                           42.7
    1e-6    7.95        285                            285
    1e-9    22.4        1498                           1498
    1e-12   63.2        7346                           7346
    0       855         1.59e9                         1.59e18   (set by the floor)

Any form that is the same as the present one for Q > 0 has the same divergence,
so by the brief this term stops here. With `_face_ratio = "bounded"` (each ratio
2 x / (x + y), already in the code) the same face carries 0.973, 7.09, 7.31,
7.31, 7.31 times the cell's load for f = 1 ... 1e-12 (finite, converging), but
17.8 at f = 0: the slope of a dry cell is written 0 where its limit along the
flow is the bed slope (S_u 4.77e-3 at f = 1e-6 ... 1e-12), so even the bounded
ratio jumps at zero. Both are model choices for AW, not rounding.

## Job B: BDF2 restart after a change (the main session's recommendation)

`LongProfileSolver._restart_where_changed(Z)` (`solvers/base.py`), called by
`FiniteVolumeSolver.evolve` and `DiffusionSolver.evolve` after the network is
read and before the first step of the call: where `_zold2` exists and either
(1) what was read differs from what was read before the last step (the bytes
of Q and B and the heads' supply and slope, `_reach_read`; `x_bl`; `z_bl`; the
outlet node's `water_surface_bl`), or (2) the bed on the network is not, to
the bit, the bed the solver last wrote (`_push_z` keeps it, `_z_written`), the
history is dropped (`_zold2 = _dt_prev = None`): the next step is the
self-starting backward-Euler step, BDF2 after it. Nothing else changes; the
evolving channel (its own `evolve`) is not touched.

Consequence to note: a model that runs another process writing `z` every step
beside one of these two solvers (e.g. `Rule(rate=uplift)` with `GravelBed`,
`tests/test_model.py`) now restarts at every step, so its steps are first
order in time. No test asserts a value of such a run (that test checks only
that z is finite). The GRLP benchmark and the golden references pass unchanged.

Tests (`tests/test_discharge_each_step.py`):
- `test_finite_volume_and_diffusion_at_a_very_small_discharge_and_at_none`
  CHANGED: it asserted the creep (first step's change > 1e-3 m, each next a
  third of the last, rtol 1e-9); it now asserts that the dry tributary's bed
  moves by less than 1e-12 m in each of the three steps. Old values (this run):
  0.183, 0.061, 0.020 m (finite volume); new: 0, 0, 0 (diffusion 4.4e-16).
- `test_after_a_change_the_older_solvers_step_as_at_the_start_of_a_run`
  (new; each solver; discharge of the lower half doubled, bed lowered by
  0.1 m by "another process", z_bl lowered 0.5 m): the step after the change
  equals, to the bit, the first step of a second solver set up on the state as
  it stands; and with no change the run differs from that (> 1e-6 m), BDF2.
- Bite (`bite_jobB_output.txt`): on the sources of b0bb23a (no restart) the
  changed test fails for both solvers and the new one for every change and
  both solvers (8 failed; the 1 passing is the evolving channel's
  `test_the_result_at_a_very_small_discharge_is_the_result_at_none`, which
  the `-k` filter also selected).

Measured (`restart_check.py`, `restart_check_output.txt`):
- creep of the dry tributary over five steps of 50 yr, largest change of its
  bed per step: before 0.1831, 0.0610, 0.0203, 0.0068, 0.0023 m (finite
  volume), 0.1806, 0.0602, 0.0201, 0.0067, 0.0022 m (diffusion); after 0 in
  every step (diffusion 4.4e-16 m in two).
- discharge of the lower half doubled (gravel reach, steps of 200 yr; the
  bed with the restart against without, after the change): finite volume
  0.284, 0.211, 0.099 m after steps 1, 2, 3 (largest at node 0: 8.7216
  against 9.0055 m after step 1); diffusion 0.306, 0.213, 0.090 m (8.5160
  against 8.8217 m). Stated, not judged.
- unchanged runs (`docs/analysis-discharge-each-step/unchanged_check.py`,
  sources of b0bb23a against Job B): all five identical to the bit
  (`unchanged_jobB_output.txt`); golden values recorded by
  `record_golden.py`: 68 arrays, largest relative change 0 against 2726f1f
  (`golden_record_output.txt`).

## The masks on Q == 0 that remain (evolving channel), and why

- `_section`: friction slope, velocity, Debord slopes, the transport law and
  the narrowing term (its hydraulic radius of 1 for laws that divide by it),
  the velocity head, `X`, `relax` (over h), `phi`: the limits written in,
  because each is a ratio of two quantities that both vanish at h = 0, Q = 0
  and whose limit depends on the path (the friction slope (Q / K(h))^2 is the
  bed slope along normal flow and 0 in a pond).
- `_floor_raw`, `_floor_table`, the 1e-7-m difference step of
  `_section_with_partials` and `_energy_rows`: the same quantities.
- `_fitted_weight` (lam = 0) and `_fitted_pair` (`dry_u`), and the same in
  `_fitted_outlet`, `_junction_below`: h / S at h = 0, Q = 0 has no limit in
  itself; written as its limit along the flow.
- `_faces` rule "law", `on`: the law's derivatives in R and S below a dry
  node (the slope carried there is written 0; at S = 0 the difference
  quotient is 0 / 0).
- `_system`, `_energy_rows`: the energy row of a dry node is h = 0 (the limit
  itself) and its Jacobian row the identity; `_newton`, `_flow_only`: h >= 0
  allowed there.
- Diffusion `_assemble`: C1 dQ / Q at Q = 0 by its limit (not touched).
REMOVED by Job A: the three Rouse masks in `_section`, and `h_cells` in
`_faces`.

## Proposals (thresholds and defaults chosen here)

- `_fitted_psi`: the form `1 - rho` below rho = 1/50 (exp(-50) = 1.9e-22,
  below the rounding of 1); the series above rho = 100 as before.
- `_fitted_pair`: rho = 0 (psi = 1) at a node with no discharge, the limit
  along the model's flow (depth as Q^(3/5)); the pond's limit would be psi
  from r = 0 at that end.
- `load_above`: part = 1 at or below the profile's base at any Rouse number.
- `_floor_parts`: rho without bound (psi = 1/2) where the friction slope is 0.
- Job B: "changed" is exact inequality of what was read and of the bed; no
  tolerance.
- The checks' discharge sequence and the errstate `under="ignore"`.

## Checks

Commands are in each script's docstring; outputs beside it.

Full suite: at b0bb23a (Job A, on a clean export of HEAD with Job A's files)
597 passed, 0 failed; at 7c5d221 (Job B) 603 passed, 0 failed
(`tests/run_tests.py all`). Before Job B's test change the suite with Job B
had 595 passed and 2 failed: the creep test, both solvers, as expected.

Job A, results where Q > 0 (`sample_runs.py`, `sample_runs_output.txt`;
sources of 2726f1f against Job A; largest |after - before| / max|before| by
field):

    ec_default             identical (no fitted weight)
    ec_fit                 thalweg 1.9e-15  floodplain 1.6e-15  width 3.5e-14  depth 8.0e-14
    ec_fit_level           thalweg 5.7e-16  floodplain 4.3e-16  width 1.5e-14  depth 2.2e-14
    ec_sand_level_fit      thalweg 9.7e-13  floodplain 1.7e-13  width 2.0e-12  depth 6.3e-13

The largest, 2.0e-12 of the width in the sand run under a given water level, is
rounding carried through four 20-yr steps of Newton solves to their tolerance.
`ec_fit_dry_tributary` (tributary 1 at Q = 0 for two steps) changes by 1.2e-7
of the bed (2.5e-5 m) and 1.1e-4 of the width (1.8 cm at the head of the WET
tributary 0): the step at the dry tributary takes about 470 parts in both
codes, the same sequence of part lengths until the last few, which then
differ by 7e-8 of their length (`parts_check.py`: 1.03049237e6
against 1.03049244e6 s); the beds then differ by the time-step error of
differently split parts. The dry tributary itself is the same to 1e-13 m.

Golden references (`record_golden.py`, the golden subset's assert_allclose
values; `golden_record_output.txt`): 68 arrays, largest relative change 0 (none
of them runs the evolving channel). The evolving channel's stored-reference
runs (`golden_mixed.py`, `golden_mixed_output.txt`, from
`tests/test_mixed_regime_flow.py`): five flow-only solves and the fixed-width
incision identical to the bit, the face that follows the fitted weight 9.4e-15.

Job A, the sequence Q -> 0 (`zero_limits_check.py`, `zero_limits_check_output.txt`;
node 15, middle of tributary 1; values at the depths `_flow_only` reached; it
converged to 1e-13 m at f = 1, 1e-3 and 0, and stopped short of it at 1e-6,
1e-9, 1e-12):

    f       h [m]      rho        psi          old r        old psi
    1       5.89e-01   3.54e-02   0.964650366  2.83e+01     0.9646504
    1e-3    9.34e-03   5.60e-04   0.999439745  1.78e+03     0.9994397
    1e-6    2.17e-04   5.45e-05   0.999945462  1.83e+04     0.9999455
    1e-9    3.70e-06   8.24e-07   0.999999176  1.21e+06     0.9999992
    1e-12   4.16e-08   3.57e-09   0.999999996  2.80e+08     1.0000000
    0       0          0          1.000000000  raises (divide; 0 / 0)

d psi / d rho = -1.000000 throughout. The factor of the Jacobian through rho,
c_u (S - h dS/dh), is 0.130, 0.130, 0.643, 0.394, 0.182 and 0 at f = 0: it does
not tend to 0 (along normal flow it tends to (13/3) / (S kappa L / 2) at the
local slope); it multiplies only entries of the dry node's own row, which is
replaced by depth zero, so it is written 0 there. Rouse layer at the same node:
Hp / max(h, Hp) = 1 and top = lift = 0 at every f (the water below the banks);
old Hp / h 1.0, 63, 2.7e3, 1.6e5, 1.4e7, and raises at 0. With the bank height
replaced by 0: top = lift = 1 at every f and at 0 (the old code: 1 at f > 0
and 0 at f = 0, `old_rouse_check_output.txt`, Rouse number 11.5, 91.6, 1135,
9830, 5.2e4, inf). With the bank at 0.2946 m (overbank at f = 1): top 1.8e-122
at f = 1, 0 at every smaller f and at 0. Every value finite at every f under
`errstate(all="raise", under="ignore")`.

Whole steps under the same errstate (`raise_run.py`, `raise_run_output.txt`):
without the fitted weight, one 20-yr step with tributary 1 at 1e-12 and at 0
raises nothing (25 and 9 parts). With the fitted weight whole steps did not
finish in 15 minutes (a step at a dry tributary takes hundreds of parts), so
there the check is of one evaluation: `_energy_rows` and `_system` with their
Jacobians at the state reached (`raise_system.py`, `raise_system_output.txt`):
no error and every value finite at f = 1e-12 and 0, with and without the fitted
weight. Not checked under the errstate: `junction="level"`, whose
`_junction_rows` takes a difference step of 1e-7 h[t], zero at a dry
tributary's last node (a division by zero in a row that is then replaced).

New tests of Job A (`tests/test_zero_discharge_limits.py`) fail without it
(`bite_jobA_output.txt`): on the sources of 2726f1f both fail (psi 0.5 at the
dry node; top 0 at no bank); with only `load_above` of 2726f1f, the Rouse test
fails.
