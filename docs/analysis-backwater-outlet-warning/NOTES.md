# Warning for a short self-formed reach above a normal-depth outlet

STATUS: COMPLETE (2026-12-10). Branch `feature/backwater-outlet-warning`, off main at b1d4be3.

## Why
Under backwater, a self-formed channel that ends at a `"normal"` outlet, with a fixed
sediment supply at its head, is linearly unstable where it is shorter than about 0.9
backwater lengths (diagnosis: `~/models/fluvtree-analysis-self-formed-backwater/NOTES.md`;
sand test: reach 20 km, hn/S0 32.6 km, cycle of about 500 yr). A property of the equations
with that boundary, not a bug. AW: "enable the boundary such that the channel >1 backwater
length. Warn otherwise." So: a warning, no error, no change to any result.

## What is coded
- `ShortReachNormalOutletWarning(BackwaterWarning)` in `src/fluvtree/hydraulics.py`,
  exported from `fluvtree.processes` beside `UnconfinedValleyWarning`.
- `GraduallyVariedFlow.check_normal_outlet(z, B)`, called by `FiniteVolumeSolver.evolve`
  before the first water-surface solve; once per hydraulics object (so once per solver).
- It warns where all of these hold, on the bed at the first `evolve`:
  1. the outlet's water level is `"normal"`;
  2. the hydraulics is `GraduallyVariedFlow` itself (`CompoundChannelFlow` holds its
     channel width, and returns no lengths);
  3. the closure is self-forming, the outlet node has no `b_engineered`, and the
     self-formed width at the outlet, `channel_width(Q, S)`, is less than the valley
     width there (not wall-bound);
  4. `length < normal_outlet_backwater_lengths * hn / S`, the factor a class attribute, 1.0.
  `S = (z_out - z_bl) / L_out` (bed slope from the outlet node to base level, along the
  channel), `hn = flow_depth_fixed_width(Q, S, channel_width(Q, S))`, `length` = the
  longest channel path (sinuosity included) from a node with water to base level.

## Choices that are AW's to confirm (proposals)
1. Backwater length = hn/S0 of the outlet section on the starting bed. The diagnosis
   used the relaxation length e hn/(m S0) with m = 1 and e = 1.0035 for the sand reach,
   so the two agree to 0.4 % there.
2. Factor 1 (AW). The continuum problem's gravest mode is neutral at 0.880; its higher
   modes are neutral at longer reaches (k 2: 1.150, k 3: 1.305, k 5: 1.502 backwater
   lengths; `critical.out` of the diagnosis), though the grid damps them (at dx 500 m
   the solver's reach of 30 km, 0.92, was already stable). A reach between 1 and about
   1.5 backwater lengths on a fine grid is therefore not shown stable by the diagnosis.
3. "Self-formed" is judged at the outlet node alone. A reach wall-bound or engineered at
   the outlet and self-formed above it does not warn; one self-formed at the outlet and
   wall-bound above it does.
4. No condition on the head boundary. The diagnosis had a fixed supply (`Q_s_0`); a head
   that carries a slope `S0` was not tested, and warns the same.
5. Fixed width (`b_engineered`) never warns. The diagnosis found it stable at 20 km, and
   the continuum problem unstable at 5 km (its backwater length is 3/10 as long, 9.8 km):
   a short fixed-width reach above a normal outlet has the same instability and is NOT
   warned about.
6. `CompoundChannelFlow` (floodplain=True) never warns: its channel is given. Not tested
   in the diagnosis.
7. Timing: the first `evolve`, on the bed as it stands then. A water level changed to
   `"normal"` after the first step is not checked.
8. The name `ShortReachNormalOutletWarning`, and that it subclasses `BackwaterWarning`
   (a filter on `BackwaterWarning` catches it).

## What was run (2026-12-10)
- Probe, sand reach of the diagnosis (S0 1.5e-4, Q 300 m3/s, valley 1500 m): 40 x 500 m
  and 8 x 2500 m warn, "20.0 km long, shorter than its backwater length of 32.6 km";
  13 x 2500 m (32.5 km) warns; 14 x 2500 m (35 km) does not; water level at hn,
  `b_engineered`, `CompoundChannelFlow`, valley 50 m (wall-bound): no warning.
- `tests/test_backwater_outlet_warning.py`: 8 passed in 0.26 s.
- Bite: with the condition replaced by `if False and ...`, "4 failed, 3 passed" (the four
  tests that expect the warning, test (a) among them); restored, `git diff` empty, 7 passed.
- Bed unchanged: `test_warning_does_not_change_the_bed` compares three steps with the
  check and with the check replaced by a no-op, `np.array_equal`.
- Default tier, `python tests/run_tests.py -j 4`, before the network-length test was added:
  "every file (tier default): 1308 passed, 0 failed, 4 skipped or expected to fail, in
  128 s (100 files, 105 jobs, 4 workers)".
- Existing tests that now emit the warning (default tier of the 43 test files that mention
  normal, backwater or GraduallyVariedFlow, run with
  `-W error::fluvtree.hydraulics.ShortReachNormalOutletWarning`: "1 failed, 861 passed,
  37 deselected, 2 xfailed"): `tests/test_checkpoint.py::test_restart_is_bit_for_bit[backwater]`
  (8.0 km against 32.6 km). Not silenced. The long tier was not surveyed.
- Nothing in the project turns warnings into errors globally (`conftest.py` only ignores
  the `valley_confined=False` message).
