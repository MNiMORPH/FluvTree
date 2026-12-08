# Golden tests (plan item A2)

STATUS: COMPLETE

Worktree `~/models/FluvTree-backwater`, branch `feature/dynamic-width`.
Only new files under `tests/golden/`, `tests/test_golden_*.py`, and this
directory. No commits.

## Log

### 1. SRLP (sand): exploration (scratch scripts, not kept in the repository)

- SRLP checkout `~/models/SRLP` at 54b23dd0ad5448ecd05408e1586afa9764b575cc
  (2025-04-11, "Add examples"), clean working tree.
- SRLP's `Network` path, run as one segment, with `Q_s_0` given: the head slope
  comes out negative (profile rising downstream, z from -44.4 to 0 m). With `S0`
  given instead, its steady state differs from FluvTree's by 0.809 m on a relief
  of 42.89 m. The single-channel `LongProfile` path (the one
  `tests/test_srlp_benchmark.py` uses) agrees far better, so the references use
  that path.
- SRLP's single-channel path with a base level other than 0 does not converge
  in time: after a 10 m base-level fall, at t = 1e10 s, its profile changes by
  16.73 m (dt = 1e6 s), and dt = 1e9, 1e8, 1e7 s differ from dt = 1e6 s by
  7.117, 7.058, 6.649 m. Reading `set_bcr_Dirichlet` (srlp.py, single-segment
  branch): `bcr = z_bl * (C1[-1]/dx_ext_2cell[-1] * 5/3 * (...)/2 + dQ_ext_2cell[-1]/Q[-1])`;
  the second term is not multiplied by `C1` (which carries dt), so each step adds
  `z_bl * dQ/Q` to the last node whatever the step. Interpretation: a bug in
  SRLP's single-channel Dirichlet boundary, harmless only for z_bl = 0. The
  reference therefore expresses a base-level fall as a profile raised by the
  same amount over a base level held at 0 (the same problem by translation).
- With a doubled supply (z_bl = 0), SRLP converges in time at first order: at
  t = 1e10 s, dt = 1e9, 1e8, 1e7 s differ from dt = 1e6 s by 8.892e-02,
  8.653e-03, 7.805e-04 m.
- FluvTree (`DiffusionSolver`, default BDF2, niter 3) against SRLP at dt = 1e6 s,
  t = 1e10 s, doubled supply: dt = 1e9, 5e8, 1e8 s give max differences
  7.960e-03, 4.147e-03, 2.923e-03 m (interior, three nodes in from each end:
  7.528e-03, 2.746e-03, 1.345e-03 m), on a change of 8.06 m.
- With matched backward-Euler steps (dt = 1e9 s, 100 steps, niter 3), the
  differences sit at the boundary nodes (node 0 for the supply step, the last
  node for the base-level step) and shrink as the grid is refined: doubled
  supply, interior max 2.479e-02, 1.179e-02, 8.445e-03 m at dx = 1000, 500,
  250 m. Interpretation: a difference between the two spatial discretizations
  (SRLP's node-centered two-cell slope against FluvTree's face conductances),
  not a difference of physics.

### 1. SRLP reference built

Command (3 min 54 s; most of it the time-converged transients at 1e6 s):

    PYTHONPATH=src python tests/golden/generate_srlp_reference.py

Output:

    supply: time-error estimate (dt vs 2 dt) 3.438e-04 m
    baselevel: time-error estimate (dt vs 2 dt) 1.250e-03 m
    wrote .../tests/golden/srlp_reference.npz (SRLP 54b23dd0ad5448ecd05408e1586afa9764b575cc, clean)

(The 1.250e-03 m for the base-level case is the largest difference between
runs at 1e6 and 2e6 s, at the first output time, 1e9 s, right after the
step.)

### 1. SRLP tests: `tests/test_golden_srlp.py`

Before writing, for each of the three tests:
(1) the code under test sets the bed elevation `z` of the network (written
back by `DiffusionSolver.evolve`); (2) the test reads `z` from the network,
`rn.get_segment_field(0, "z")`, at the nodes where SRLP's `z` is stored; (3) the
same object. The steady test also reads `SandClosure.k_Qs` against SRLP's
`k_Qs` (the same coefficient, compared exactly).

Measured (scratch `srlp_measure.py`, FluvTree default BDF2, niter 3):
- steady: max |dz| 9.047e-03 m, relief 42.094 m (2.149e-04 of relief; the live
  benchmark allows 1e-3 of relief).
- supply doubled, FluvTree dt = 1e8 s, at t = 1e9, 3e9, 1e10, 3e10, 1e11 s:
  max |dz| 2.91e-03, 1.79e-03, 2.92e-03, 4.87e-03, 8.16e-03 m (changes from
  the steady state 2.55, 4.50, 8.06, 13.33, 22.16 m). At dt = 2.5e7 s:
  6.94e-04, 1.52e-03, 2.89e-03, 4.87e-03, 8.16e-03 m: the later times are
  time-converged, so their difference is the spatial one.
- base level -10 m, dt = 1e8 s: 7.25e-03, 2.06e-03, 1.40e-03, 2.30e-03,
  3.82e-03 m (changes 8.75, 9.32, 9.65, 9.82, 9.91 m). The first (1e9 s) is
  mostly FluvTree's time error: 2.31e-03 m at dt = 2.5e7 s.
- run time: 4.94 s for the three tests.

Proposed tolerance: atol 1.0e-2 m on every node, every time (largest measured
9.05e-03 m, the steady state).

Break-it (scratch `breakit.py` + `break_srlp.py`: monkeypatches in a scratch
process, no source file edited):

| broken | steady | supply | base level |
|---|---|---|---|
| none | pass | pass | pass |
| `k_Qs` x 1.01 | FAIL (k_Qs equality; the profile alone differs by 0.509 m) | FAIL 0.0397 m | FAIL 0.0266 m |
| exponent `p` x 1.01 | FAIL 3.109 m | FAIL 0.169 m | FAIL 0.121 m |
| outlet `x_bl` 500 m (one dx) too far | FAIL 0.0509 m | FAIL 0.0411 m | FAIL 2.423 m |
| base level 0.1 m low | FAIL 0.109 m | FAIL 0.0902 m | FAIL 0.0896 m |
| backward Euler instead of BDF2 | pass (expected: the steady state has no time scheme) | FAIL 0.0422 m | FAIL 0.134 m |

Also measured (scratch `srlp_break.py`): porosity `lambda_p` 0.35 -> 0.3535
leaves the steady state unchanged (as it must) and moves the supply transient
by 1.79e-02 m at 1e10 s and 4.06e-02 m at 1e11 s, the base-level transient by
1.50e-02 to 1.65e-02 m: above the proposed tolerance. (The test also asserts the
closure's `lambda_p` equals SRLP's.)

### 2. GRLP (gravel) transient: exploration

- `~/models/GRLP` is at 0650410 with an uncommitted edit of `grlp/grlp.py`
  (valley narrowing by incision, opt-in). The reference therefore takes GRLP
  from the repository at the commit of `tests/gravel_river/reference.npz`,
  366fb3e5379565592c512923b2dafc338738e3a9 (`git describe`:
  v2.1.0-194-g366fb3e; `grlp.__version__` 2.1.0), exported with `git archive`
  into a temporary directory, so that the working tree cannot enter it. At that
  commit GRLP reproduces all four stored steady states from a flat bed with
  max |dz| = 0.000e+00 m.
- Calling GRLP's `evolve_threshold_width_river_network(nt=1, ...)` repeatedly
  is backward Euler throughout: GRLP's `solver.evolve` sets `zold2 = None` at the
  first step of every call ("bootstraps with one backward-Euler step"), while
  FluvTree's `DiffusionSolver` keeps its history across `evolve` calls. Stepping
  both one step per call, Euler (niter 3) matched to 1.705e-13 m; GRLP Euler
  against FluvTree BDF2 differed by 4.036e-01 m after the second step. With
  matched starts (one call per interval in GRLP, a new FluvTree solver per
  interval), BDF2 agreed to <= 1.023e-12 m on all four topologies at Picard
  tolerances 1e-4 and 1e-10 m.

### 2. GRLP transient reference built

    PYTHONPATH=src python -W ignore tests/golden/generate_grlp_transient_reference.py

    single_segment: steady state from a flat bed vs gravel_river/reference.npz: max |dz| = 0.000e+00 m
    symmetric_confluence: ... max |dz| = 0.000e+00 m
    asymmetric_Q_confluence: ... max |dz| = 0.000e+00 m
    multi_level: ... max |dz| = 0.000e+00 m
    baselevel / single_segment: largest change from the steady state 9.021 m
    baselevel / symmetric_confluence: largest change from the steady state 8.824 m
    baselevel / asymmetric_Q_confluence: largest change from the steady state 9.382 m
    baselevel / multi_level: largest change from the steady state 8.983 m
    supply / single_segment: largest change from the steady state 150.911 m
    supply / asymmetric_Q_confluence: largest change from the steady state 157.571 m
    wrote .../tests/golden/grlp_transient_reference.npz (GRLP 2.1.0, 366fb3e5379565592c512923b2dafc338738e3a9)

Reproducibility: rerun, and every array compared with `np.array_equal` against
the first file (scratch `cmp_npz.py`, the date excluded): "keys 17 differing
(date excluded): []".

### 2. GRLP transient test: `tests/test_golden_grlp_transient.py`

(1) the code sets the bed elevation `z` of every segment of the network
(`DiffusionSolver.evolve` with `GravelClosure()`); (2) the test reads `z` of
every segment from the network after each of five intervals (1, 4, 15, 30, 50
steps of 3.15e8 s); (3) the same object.

Measured max |dz| per interval (scratch `grlp_measure.py`):

    baselevel single_segment: 0.000e+00 5.684e-14 5.684e-14 5.684e-14 1.705e-13
    baselevel symmetric_confluence: 0.000e+00 2.842e-14 1.137e-13 1.705e-13 1.705e-13
    baselevel asymmetric_Q_confluence: 0.000e+00 0.000e+00 5.684e-14 2.274e-13 5.684e-14
    baselevel multi_level: 5.684e-14 1.137e-13 3.979e-13 6.821e-13 9.663e-13
    supply single_segment: 0.000e+00 1.137e-13 1.421e-13 2.842e-13 5.116e-13
    supply asymmetric_Q_confluence: 2.842e-14 5.684e-14 8.527e-14 2.842e-14 1.705e-13

Proposed tolerance: atol 1e-9 m (largest measured 9.663e-13 m). Run time 2.34 s
for the six cases.

Break-it (scratch `break_grlp.py`), largest |dz| reported by the failing
assertion:

| broken | bl single | bl sym. conf. | bl asym. conf. | bl multi-level | supply single | supply asym. conf. |
|---|---|---|---|---|---|---|
| none | pass | pass | pass | pass | pass | pass |
| `k_Qs` x 1.01 | FAIL 0.0130 | FAIL 0.0130 | FAIL 0.0159 | FAIL 0.0159 | FAIL 0.0728 | FAIL 0.0902 |
| exponent `p` x 1.01 | FAIL 0.0482 | FAIL 0.0482 | FAIL 0.0596 | FAIL 0.0595 | FAIL 0.248 | FAIL 0.306 |
| outlet `x_bl` 20 m (1 % of dx) too far | FAIL 0.0701 | FAIL 0.0701 | FAIL 0.102 | FAIL 0.102 | FAIL 0.0561 | FAIL 0.0861 |
| confluence land area x 1.01 | pass (no confluence) | FAIL 7.22e-05 | FAIL 3.50e-04 | FAIL 1.83e-04 | pass (no confluence) | FAIL 2.23e-04 |
| backward Euler instead of BDF2 | FAIL 0.172 | FAIL 0.173 | FAIL 0.183 | FAIL 0.188 | FAIL 0.685 | FAIL 0.796 |

SRLP reproducibility: the generator rerun (3 min 54 s), every array compared
with `np.array_equal` against the first file (scratch `cmp_npz.py`, the date
excluded): "keys 28 differing (date excluded): []".

### 3. Flow: what was compared before, and what is tested here

All three stored benchmarks (MASCARET, HEC-RAS, D-Flow FM) compared the outside
models with the energy rows of `EvolvingChannelSolver._system`, solved by
`docs/analysis-mascaret-check/ours.py` (cell centers). The task names
`GraduallyVariedFlow`; on a channel with a floodplain that is its subclass
`CompoundChannelFlow` (divided channel; `floodplain_interaction="debord"` for
Debord), the flow of `FiniteVolumeSolver`. The tests here use
`CompoundChannelFlow` with the stored geometry given explicitly
(`b_engineered` = b, `bank_height` = bank, closure with the hydraulic radius,
nodes every 500 m from x = 0, base level at x_bl = 202 km).

Measured first (scratch `flow_probe.py`): on the 2-km cells, `CompoundChannelFlow`
against the stored `EvolvingChannelSolver` profiles (`case_*_m1.json`) differs by
1.78e-15 m at normal flow, 7.00e-02 m (drawdown, at 200 km) and 5.42e-03 m
(overbank, at 184 km); at 500 m by 5.54e-03 and 3.37e-04 m. The two tiers'
energy equations are discretized differently and converge together.

Anomaly, HEC-RAS at 100 m (scratch `flow_probe3.py`): overbank, FluvTree at
100 m against HEC-RAS at 100 m differs by 4.97e-03 m at 172 km, more than at
500 m (3.24e-04 m). FluvTree is converged in the spacing there (25 m against
100 m: 4.21e-06 m; 100 m against 500 m: 1.08e-04 m); HEC-RAS at 100 m against
HEC-RAS at 500 m differs by 5.10e-03 m at 172.5 km. Not explained (the HEC-RAS
report found its water-surface tolerance has no effect). The tests therefore
use HEC-RAS at 2000 m and 500 m only. Open item.

MASCARET's stored full profiles: `docs/analysis-delft-benchmark/mascaret_<case>.json`
and `docs/analysis-hecras-benchmark/mascaret_profiles.json` hold the same
arrays (checked with `np.array_equal` in `flow_probe.py`).

### 3. Flow reference built

    python tests/golden/generate_flow_reference.py

It copies, without running any outside model, the stored results and records
the sha256 of each of its 11 source files inside the reference (printed by the
command; e.g. `2c24e077...  docs/analysis-hecras-benchmark/hecras_500_hec_default.json`).
Reproducibility: rerun, "keys 47 differing (date excluded): []".

### 3. Flow tests: `tests/test_golden_flow.py`

For every test: (1) the code under test sets the flow depth `h` at each node
(`CompoundChannelFlow.solve`, standard step) and hence the water surface,
thalweg + h; (2) the test reads `fields(z)["water_surface"]` after `store`, at
FluvTree's nodes, against the outside model's water level at a section or node
at the same x (asserted equal; no interpolation); (3) the same object (water
surface elevation at the same x). The convergence test reads the largest of
those differences at two spacings.

Measured (scratch `flow_measure.py`), max |FluvTree - model|, m:

| model | case | measured | where | proposed tolerance |
|---|---|---|---|---|
| HEC-RAS 6.6, 500 m | normal | 1.564e-05 | 0.0 km | 1e-4 |
| HEC-RAS 6.6, 500 m | drawdown | 1.505e-03 | 200.5 km (outlet section) | 3e-3 |
| HEC-RAS 6.6, 500 m | overbank | 3.239e-04 | 182.0 km | 1e-3 |
| HEC-RAS 6.6, 2000 m | drawdown | 2.624e-02 | 200.0 km | (ratio test) |
| HEC-RAS 6.6, 2000 m | overbank | 5.295e-03 | 182.0 km | (ratio test) |
| HEC-RAS ratio 2000/500 | drawdown | 17.4 | | > 8 |
| HEC-RAS ratio 2000/500 | overbank | 16.3 | | > 8 |
| MASCARET v9.1.1 (FluvTree Debord) | normal | 3.325e-03 (median 3.319e-03) | 0.0 km | 5e-3 |
| MASCARET | drawdown | 7.855e-03 (median 3.622e-03) | 156.5 km | 1e-2 |
| MASCARET | overbank | 4.924e-03 (median 3.100e-03) | 160.5 km | 7e-3 |
| D-Flow FM, x <= 190 km | normal | 4.369e-04 | 190.0 km | 1e-3 |
| D-Flow FM, x <= 190 km | drawdown | 8.071e-04 | 184.0 km | 2e-3 |
| D-Flow FM, x <= 190 km | overbank | 1.186e-02 | 181.0 km | 1.5e-2 |
| D-Flow FM, all x (not tested) | normal / drawdown / overbank | 1.703e-03 / 3.455e-02 / 1.186e-02 | 201.5 / 201.5 / 181.0 km | |

D-Flow FM's last two daily maps are identical (max difference 0.000e+00 m in
all three cases): its stored state is steady.

Known reasons, kept out of the tested region or stated:
- D-Flow FM's water-level boundary sits outside its last node (`Izbndpos = 0`,
  docs/analysis-delft-benchmark/REPORT.md: -1.4501 m at x_bl against -1.5 m
  imposed); the comparison stops at 190 km, where the drawdown difference has
  fallen to 8.07e-04 m. The cut-off 190 km is a proposal.
- MASCARET carries 3.3 mm at normal flow that HEC-RAS and D-Flow FM do not
  (both within 1.6e-05 and 4.4e-04 m of FluvTree upstream of 190 km). Its
  tolerances are therefore set on MASCARET's level of agreement, not
  FluvTree's.
- D-Flow FM overbank, 1.186e-02 m at 181 km, is a real difference, not hidden:
  the tolerance (1.5e-2) only holds it where it is. Measured (scratch
  `alpha_probe.py`): with FluvTree's velocity-distribution coefficient alpha
  set to 1 (monkeypatched), FluvTree against D-Flow FM overbank falls to
  2.963e-03 m (at 178.5 km), and against MASCARET from 2.557e-02 to
  1.653e-02 m. Interpretation (hypothesis): D-Flow FM's 1D momentum equation
  carries no velocity-distribution coefficient for the compound section,
  FluvTree's energy equation does (as HEC-RAS's does, and HEC-RAS agrees with
  FluvTree to 3.2e-04 m there).

Run time: 11 tests in 0.52 s.

Break-it (scratch `break_flow.py`), largest |dz| (m) in the failing assertion;
"div" = divided channel, "deb" = Debord:

| broken | HEC normal | HEC drawdown | HEC overbank | HEC order drawdown | HEC order overbank | MAS normal | MAS drawdown | MAS overbank | DFM normal | DFM drawdown | DFM overbank |
|---|---|---|---|---|---|---|---|---|---|---|---|
| none | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| Manning n x 1.01 (both parts) | FAIL 0.0260 | FAIL 0.0288 | FAIL 0.0260 | FAIL | FAIL | FAIL 0.0295 | FAIL 0.0365 | FAIL 0.0295 | FAIL 0.0260 | FAIL 0.0290 | FAIL 0.0260 |
| bank height x 1.01 | FAIL 0.0492 | FAIL 0.0492 | FAIL 0.0492 | FAIL | FAIL | FAIL 0.0458 | FAIL 0.0458 | FAIL 0.0472 | FAIL 0.0492 | FAIL 0.0492 | FAIL 0.0492 |
| base level 500 m (one cell) further | FAIL 0.0730 | FAIL 0.208 | FAIL 0.00264 | FAIL | FAIL | FAIL 0.0731 | FAIL 0.209 | pass | FAIL 0.0177 | FAIL 0.0237 | pass |
| Debord switched (on <-> off) | pass | pass | FAIL 0.0230 | pass | FAIL | pass | pass | FAIL 0.0256 | pass | pass | pass |
| alpha = 1 | pass | pass | FAIL 0.00938 | pass | FAIL | pass | pass | pass | pass | pass | pass |

The passes are where the broken thing does not act: in bank there is no
floodplain, so neither Debord nor alpha acts (alpha is 1 in a single
section); a base level moved 500 m further changes the overbank level by
2.64e-03 m at most, below the MASCARET and D-Flow FM tolerances (7e-3,
1.5e-2), and is caught by the HEC-RAS overbank test; Debord switched off in
the D-Flow FM comparison would mean Debord on against D-Flow FM's divided
channel, which differs from it by less than 1.5e-2 (the 500-m Debord-vs-divided
difference against D-Flow FM was 1.08e-02 m in `flow_probe.py`). Every
broken mechanism fails at least one test.

SRLP generator, provenance text only: `provenance__inputs` printed the output
times as `np.float64(...)`; changed to plain floats and the file regenerated.
Against the first file: "keys 28 differing (date excluded):
['provenance__inputs']", every array equal.

### 4. Cross-tier: evolving channel at fixed width against the finite-volume solver (transient)

Reasoning before measuring. The two are the same problem at a steady state
(uniform flow, no storage term), which `tests/test_fixed_width_dynamic.py`
already tests. In a transient they differ by construction in three ways:
(1) storage: the finite-volume solver puts every gain or loss over the valley
width B at once (one elevation per cell, the channel always bankfull), while the
evolving channel gains in its channel and hands bed material to the floodplain
through the exchange at a finite rate (`Xi`), so its bank height departs from
the flow depth; (2) flow: the finite-volume solver without hydraulics uses
normal flow on the bed slope, the evolving channel solves the energy equation
(gradually varied) at every step; (3) time: the finite-volume solver is BDF2,
the evolving channel backward Euler.

Measured (scratch `tier_step.py`; gravel river of
`tests/test_dynamic_against_base.py`, supply doubled, b_engineered = the
self-formed width at the initial slope, 103.69 m, in a valley of 500 m; read:
the evolving cell's volume-mean elevation change, (b dz_t + (B - b) dz_f) / B,
against the finite-volume dz):
- steps of 25 yr, `Xi` = 10 and `Xi` = 1000 give the same numbers to the
  printed digits; with the finite-volume solver as is (BDF2 after its first
  step): 2.148e-03 m after step 1, then 1.923e-01, 2.328e-01, 2.279e-01 m
  (changes of 3.5 to 8.4 m).
- with a new finite-volume solver each step (so backward Euler, as the evolving
  channel): 2.148e-03, 2.522e-03, 2.667e-03, 2.747e-03, 2.800e-03,
  2.837e-03 m over six steps of 25 yr (change 10.1 m); at steps of 2.5 yr,
  1.126e-03 to 2.135e-03 m (change 3.0 m). The thalweg moves 2.0 to 2.3 cm more
  than the floodplain in every case (dz_t 10.16 against dz_f 10.14 m at the
  sixth 25-yr step): the bank height lags the flow depth.
- `Xi` = 0.1 (the value of the existing steady tests), steps of 25 yr: the
  first step did not finish in 100 s (timeout, no output). Not investigated;
  the filling head channel under a doubled supply
  (`tests/test_dynamic_against_base.py`, `tests/test_arrival_rule.py`) is a
  candidate, untested.

Decision: no transient test written. With matched time schemes the two agree
to 2 to 3 mm on changes of 3 to 10 m, but they are not the same problem (the
floodplain store and the flow differ by design, items 1 and 2 above), and the
residual does not vanish as the exchange grows (`Xi` 10 and 1000 alike), so a
tolerance on it would be a tolerance on an undiagnosed difference. A true
identity would need the evolving channel with its exchange instantaneous AND
normal flow, which it does not offer. What remains possible, and is a proposal
for AW: a convergence test (the difference falling with the step and the cell
size), after the residual's source is known.

### Whole suite

    ls tests/*.py tests/gravel_river/test_*.py | PYTHONPATH=src xargs -P 8 -n 4 python -m pytest -q

44 files in 11 batches; result lines:

    26 passed in 6.07s
    39 passed in 7.69s
    33 passed in 2.18s
    34 passed in 10.86s
    23 passed in 2.53s
    24 passed in 13.24s
    30 passed in 22.63s
    47 passed in 25.89s
    23 passed in 21.65s
    29 passed in 234.13s (0:03:54)
    37 passed in 333.18s (0:05:33)

(345 passed, none failed or skipped; wall time 5 min 34 s.) New tests: 3 + 6 +
11 = 20, together under 8 s.

## Open items

- HEC-RAS at 100 m differs from HEC-RAS at 500 m by 5.1 mm overbank at 172 km,
  while FluvTree is converged there; unexplained, and the 100-m profiles are
  not used in the tests.
- SRLP's single-channel Dirichlet boundary adds `z_bl * dQ/Q` per step
  regardless of dt (a bug in SRLP, not FluvTree); worked around by
  translation. SRLP's `Network` path with `Q_s_0` gives a negative head slope.
- D-Flow FM overbank 1.19 cm: with alpha = 1 in FluvTree it falls to 3.0 mm
  (hypothesis: D-Flow FM's 1D momentum equation has no velocity-distribution
  coefficient).
- Cross-tier transient: not written (section 4); the evolving channel at fixed
  width with `Xi` = 0.1 under a doubled gravel supply did not finish one 25-yr
  step in 100 s.
- All tolerances, the 190-km cut-off for D-Flow FM, and the ratio > 8 are
  proposals for AW.

## Decision, 2026-12-03

AW defers the testing choices to the main session. The tolerances, the 190 km limit of the D-Flow FM comparison and the spacing ratio above 8 are adopted as proposed above. The overbank difference from D-Flow FM (1.19e-2 m) is under investigation (docs/analysis-delft-overbank/).

## Added 2026-12-03, evening: D-Flow FM with its SOBEK-RE flow solver

At AW's request ("build the Goldens based on Sobek-RE"). Reference
`tests/golden/sobekre_reference.npz` (generator `generate_sobekre_reference.py`,
which copies from `docs/analysis-sobek-implicit1d`; a rerun reproduces every
array), tests `tests/test_golden_sobekre.py` (6 tests, 13 s). Nothing is
interpolated: the flow is compared at FluvTree's 500-m nodes, the bed on the
reference's own 200-m nodes.

Largest difference measured, FluvTree minus reference, and the tolerance adopted
(about 1.5 times it; a proposal, adopted under AW's deferral above):

| quantity | case | measured [m] | tolerance [m] |
|---|---|---|---|
| water surface | normal flow | 3.62e-04 | 1e-3 |
| water surface | drawdown | 1.74e-03 (outlet) | 3e-3 |
| water surface | overbank backwater | 5.48e-03 (x = 180.5 km) | 8e-3 |
| bed, 1, 5, 20, 50 yr | equilibrium | 0.0000, 0.0000, 0.0000, 0.0001 | 5e-4 each |
| bed, 1, 5, 20, 50 yr | level raised 3 m (rise 0.30 to 2.72 m) | 0.0009, 0.0058, 0.0215, 0.0293 | 2e-3, 1e-2, 3e-2, 4.5e-2 |
| bed, 1, 5, 20, 50 yr | supply doubled (rise 1.36 to 7.96 m) | 0.0352, 0.0033, 0.0054, 0.0084 | 5e-2, 6e-3, 1e-2, 1.5e-2 |

The tests bite (`sobekre_bite.py`, `sobekre_bite_output.txt`): with the supply
raised by 2 % every bed case fails (0.0323 to 0.2908 m), and with Manning's n
raised by 1 % every flow case fails (0.0259 to 0.0284 m).

On 1-km cells FluvTree differs from the same reference by more (level raised:
0.0056, 0.1217, 0.0462, 0.0635 m; supply doubled: 0.0599, 0.0543, 0.0541,
0.0563 m; a scratch run, not stored): the difference falls as FluvTree's cells
approach the reference's nodes. The reference's stored map at 0 yr is not
used: it is taken after its first morphological step.

