# Door 3: the coupled rock solver on the Whitewater V2 bedrock profile

STATUS: COMPLETE (steps 1 to 3 done; stopped for AW as asked)

The first check of the coupled rock-and-alluvium FiniteVolumeSolver against a problem it was not built from: the
saved fastscapelib V2 constant-rate fit of the Whitewater Middle Fork bedrock profile (MississippiBedrockTopography
scripts/68), as rerun with FluvTree's StreamPower by scripts/72.

## Code used

- FluvTree: `src/` of commit 2336c48 (FiniteVolumeSolver as of c791e67; `git diff c791e67 2336c48 -- src` is empty),
  exported with `git archive 2336c48 src` to a scratch folder and put on PYTHONPATH, because another agent was
  changing `src/fluvtree/solvers/finite_volume.py` in this worktree while these runs were made. The `.out` files
  print the import path (`.../src_2336c48/src/fluvtree`); their "worktree HEAD" line is the worktree's state at
  run time, not the code run.
- MississippiBedrockTopography: read only. `whitewater_check.py` imports scripts/68 (with fastscapelib stubbed, as
  scripts/72 does, and no bytecode written) for its `setup`, `outlet` and `misfit`, and reads
  `new_data/whitewater/profile/{model_fit_v2_rate.npz, model_Middle_v2_rate.csv, fluvtree_check_v2_rate.npy}`.

Every command is run from the worktree root, with `S` the snapshot's `src`:

    PYTHONPATH=$S /home/awickert/anaconda3/bin/python docs/analysis-door3/whitewater/whitewater_check.py <args>

Each run writes `profile_<tag>.npy` (the profile, mouth first, 665 values) and its output is saved as `<tag>.out`.

## What 2.711454 m is

The objective of scripts/68 (`misfit`: the root mean square of three data classes weighted equally, the on-rock
residuals, the wells' rock-top bound violations and the lidar-floor bound violations) evaluated on the profile at
present (t0 = 820234 yr after the start) that FluvTree's StreamPower produces when it reruns the saved V2
constant-rate fit (K ratios 0.6093, 2.8688, 1.9411, 1.007; 2428 steps of 337.82 yr). It is printed by scripts/72 in
`new_data/whitewater/profile/fluvtree_check_v2_rate.out`:

    objective: FluvTree 2.711454 m; on the csv profile 2.711193 m

The fit itself (`model_v2_rate.out`, line 10) reports it to two decimals: "objective 2.71 m". scripts/72 also
reports, against the fastscapelib profile `model_Middle_v2_rate.csv`: "max |dz| 0.4755 m, RMS 0.0203 m".

## Results, in the order they were taken

### 1. StreamPower reproduces scripts/72 exactly

    ... whitewater_check.py sp 1                      (sp_x1.out)

    run: 0.2 s
    against model_Middle_v2_rate.csv (fastscapelib, 2 decimals): max |dz| 0.4755 m, RMS 0.0203 m
    against scripts/72 fluvtree_check_v2_rate.npy: max |dz| 0.0000e+00 m
    objective (scripts/68 misfit): 2.711454 m; on the csv profile 2.711193 m

### 2. The coupled solver in bare-rock mode

Setup: one segment, rock `z_floor` = surface `z` (h = 0), `Q_s_0 = 0`, `floor_scale` H = 0.5 m, `rock_m` = 0.45,
sand closure of `common.py` (it only matters through the alluvium rows), tol 1e-10 m, `step_control=False`. Every
step: `rock_K` set to the per-node K of scripts/68 (from the rock group at each node's start-of-step elevation), and
the outlet node's `z_bl` set to scripts/68's zout(t) at the step's start. Time in years, K in m^(1-2m)/yr.

**(a) Q = drainage area, as scripts/72 gives StreamPower.** Newton stalls:

    ... whitewater_check.py fv 1 start solver 1       (fv_x1_start_solver_q1.out)

    run: 9.9 s
    Newton non-convergence warnings: 20, largest imbalance 2.179e-01 m
    Newton iterations per step: max 30, mean 3.38; steps taken as BDF2 (c != 0): 0 of 2428; max |z - z_r| at the end 0.000e+00 m
    against model_Middle_v2_rate.csv (fastscapelib, 2 decimals): max |dz| 3.1789 m, RMS 0.4150 m
    against profile_sp_x1.npy (StreamPower): max |dz| 3.6544e+00 m, RMS 4.2203e-01 m
    objective (scripts/68 misfit): 2.759807 m; on the csv profile 2.711193 m

Diagnosis (scratch script, at the first non-converged step): the imbalance sits in the alluvium rows (2.4e-7 m,
against 5.2e-14 m in the rock rows); the sand closure's flux at "discharge" = A (up to 8.3e8) reaches
1.35e12 m^3/s on a face, so h drifting by 2e-7 m off zero carries a large flux g(h) F and its derivative F/H,
which Newton cannot drive below tol. Bare rock still evaluates the alluvial closure at full discharge.

**(b) Q = 1e-7 A and K x (1e-7)^(-0.45), the same rock rate K A^m S.** The alluvium rows now see realistic
discharges (up to 83 m^3/s):

    ... whitewater_check.py fv 1 start solver 1e-7    (fv_x1_start_solver_q1e-7.out)

    run: 3.7 s
    Newton non-convergence warnings: 0
    Newton iterations per step: max 1, mean 1.00; steps taken as BDF2 (c != 0): 0 of 2428; max |z - z_r| at the end 5.684e-14 m
    against model_Middle_v2_rate.csv (fastscapelib, 2 decimals): max |dz| 0.4755 m, RMS 0.0203 m
    against profile_sp_x1.npy (StreamPower): max |dz| 1.3188e-11 m, RMS 2.7950e-12 m
    against scripts/72 fluvtree_check_v2_rate.npy: max |dz| 1.3188e-11 m
    objective (scripts/68 misfit): 2.711454 m; on the csv profile 2.711193 m

The coupled solver reproduces StreamPower to 1.3e-11 m and the objective to all six decimals. Every step is
backward Euler: the outlet's z_bl changes every step, and the solver's restart check (`_restart_where_changed`)
drops the BDF2 history whenever base level changes. That is why it matches the sweep (the same discretization).

### 3. Longer steps, and BDF2

A fine reference: StreamPower at 1/64 of the fit's step (155,392 steps):

    ... whitewater_check.py sp 0.015625               (sp_x0.015625.out)
    run: 11.7 s
    objective (scripts/68 misfit): 2.708758 m

(at 1/32: objective 2.708795 m, max |dz| from the 1/64 profile 2.7137e-02 m, `sp_x0.03125.out`).

Variants, all at Q = 1e-7 A: outlet at the step's `start` (scripts/68) or `end`; history `solver` (as the solver is:
backward Euler, since base level moves every step) or `keep` (the base-level change hidden from the restart check
in the script, so BDF2 runs; 2427 of 2428 steps taken as BDF2 at x1). Command:
`... whitewater_check.py fv <x> <start|end> <solver|keep> 1e-7`, output `fv_x<x>_<bl>_<hist>_q1e-7.out`.
StreamPower at the same step and outlet convention (`sp <x>` and `sp <x> end`) agrees with `solver` to 1.3e-11 m
or better at x1, x2, x5 and x10 (start: printed in the `fv_*_start_solver` outputs; end: max |dz| between
`profile_fv_x<x>_end_solver_q1e-07.npy` and `profile_sp_x<x>_end.npy`, 1.27e-11, 8.7e-12, 2.5e-12, 1.3e-12 m,
computed inline with numpy), so its rows are not repeated.

Objective (scripts/68 misfit) [m]; the reference is 2.708758 m, the fit's 2.711454 m:

    step   steps   run [s]   BE start   BE end     BDF2 start   BDF2 end
    x0.25  9712    16        -          2.708479   -            2.708721
    x0.5   4856    8.5       -          2.708229   -            2.708701
    x1     2428    3.7-4.1   2.711454   2.707721   2.712459     2.708702
    x2     1214    2.0-2.2   2.715148   2.706941   2.717026     2.708697
    x5     486     0.8-0.9   2.730911   2.704785   2.735943     2.708999
    x10    243     0.4-0.5   2.774235   2.703665   2.784341     2.710385

Profile against the 1/64 reference, max |dz| / RMS [m]:

    step   BE start              BE end                BDF2 start            BDF2 end
    x0.25  -                     4.6411e-01/2.2253e-02 -                     9.5631e-01/4.3866e-02
    x0.5   -                     1.0346e+00/4.8100e-02 -                     2.2243e+00/9.8421e-02
    x1     1.9790e+00/1.0905e-01 1.9706e+00/9.1840e-02 5.3880e+00/2.3472e-01 5.3813e+00/2.2582e-01
    x2     5.4144e+00/2.6169e-01 5.4012e+00/2.3306e-01 7.1827e+00/3.4552e-01 7.1711e+00/3.2082e-01
    x5     7.4584e+00/4.6781e-01 7.2729e+00/3.5434e-01 1.3369e+01/7.5128e-01 1.3351e+01/6.7864e-01
    x10    1.1163e+01/8.5295e-01 1.1111e+01/6.1012e-01 1.9612e+01/1.3805e+00 1.9597e+01/1.2202e+00

The largest difference is at node 639 to 640 (s = 63.9 km, slope 0.084 in the reference), a steep knickpoint
near the head, for both methods (x1 end: BDF2 5.381 m, backward Euler 1.971 m; x0.25 BDF2 0.956 m).

Newton: no non-convergence warnings in any run at Q = 1e-7 A; at most 2 iterations per step. h stays at
round-off (largest |z - z_r| at the end 5.1e-13 m).

Reading (measurement first, interpretation marked):

- The objective with the outlet set at the step's start (scripts/68's convention) drifts upwards with the step:
  2.711 at x1, 2.731 at x5, 2.774 at x10 (backward Euler), and slightly more with BDF2. With the outlet at the
  step's end, it drifts downwards for backward Euler (2.7037 at x10) and stays within 0.0017 m of the reference
  with BDF2 at x10 (2.710385 against 2.708758; 2.7087 to 2.7090 from x0.25 to x5).
- The profile error is first order in the step for both methods (halving the step roughly halves it), and BDF2's
  is about twice backward Euler's at the same step. BDF2 does not gain an order here. Hypothesis, not tested: K
  is set from the start-of-step elevation and jumps where a node crosses a rock-unit boundary, which is a
  first-order lag and a discontinuity in the forcing, and BDF2 is not monotone at a sharp knickpoint.
- The fit's own step (x1) already carries a profile error of up to 1.98 m (RMS 0.109 m) against the 1/64
  reference, and an objective error of 0.0027 m.

## What a clean API would need

- A bare-rock run without the alluvial closure: with h = 0 and no supply the alluvium rows should be identically
  satisfied, but they evaluate the closure's flux at the network discharge, and with Q = drainage area Newton
  stalls (2a). Either skip the closure where the cover is zero, or let the rock law take its own Q (area) apart
  from the closure's discharge.
- Per-node K reset between steps works by setting `solver.rock_K` to a list of node arrays; a callable
  K(z, z_r) evaluated inside the step would remove the start-of-step lag.
- A base level that moves in time: setting the outlet node's `z_bl` between steps works, but every change drops
  the BDF2 history, so the solver is backward Euler throughout. A base-level history z_bl(t) given to `evolve`
  (or a flag saying the change is smooth) would let BDF2 run; here that was done by editing the private
  `_read_at_step` in the script.
