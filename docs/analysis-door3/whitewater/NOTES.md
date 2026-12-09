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

# Front end: the V2 fit through SandBed with rock (feature/door3, 88fae02)

STATUS: COMPLETE (see the end of this section)

The same fit run through the public front end only: `SandBed(valley_confined=False, rock_K, rock_m=0.45,
rock_discharge="A", floor_scale=0.5, base_level=..., tol=1e-10)`, `proc.rock_K` reset before every step to the per-node
K of scripts/68 (rock group at each node's `z_floor` at the step's start), `proc.step(dt)`. Script: `frontend_check.py`
(its docstring lists every input and choice). src/ is 88fae02, unchanged (`src changes: none` in each `.out`). Every
command is run from the worktree root:

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-door3/whitewater/frontend_check.py <mode> <kx> <bl> [Q_s_0]

Output saved as `fe_<mode>_x<kx>_<bl>[_qs<Q_s_0>].out`; profiles `profile_fe_*.npy` (rock, mouth first, 665 values).

Choices of mine (PROVISIONAL): the closure's discharge Q = 1e-7 A [m^3/s] (83 m^3/s at the mouth; not checked against a
gauge), SandBed's sand of `common.py` (D 0.5 mm, n 0.035, tau_crit_bank 6 Pa), SRLP (`valley_confined=False`) for the
bare and the veneer runs alike, time in seconds (K / YR, YR = 365.25 d).

## What the public API does not let me do, and the workaround

- `step_control`: `DiffusionProcess.step` calls `evolve` with its default `step_control=True`; there is no argument for
  it. Without hydraulics this only matters if a step fails to converge (then it is halved, and later steps grow back by
  10 % per sub-step). The script records `last_substeps` to show whether it acted.
- Outlet timing: `base_level` is taken at each step's end. scripts/68 (and StreamPower's rerun, `profile_sp_x1.npy`)
  set the outlet at the step's start. Workaround through the public argument: `base_level(t) = zout(t - dt)` (`bl =
  start`); `bl = end` is `base_level(t) = zout(t)`, the front end as it is meant to be used.
- Counting BDF2 restarts: not exposed; the script wraps the solver's private `_bdf2_weights` to record each step's c
  (read only, it changes nothing).

## 1. Bare rock at the fit's step

    ... frontend_check.py bare 1 start      (fe_bare_x1_start.out)
    run: 6.6 s; network time at the end 820234.2 yr; outlet z_bl at the end 143.1802 m
    Newton non-convergence warnings: 0
    Newton iterations per step (last solve of the step): max 4, mean 1.82, total 4425; sub-steps per step: max 1, total 2428
    steps where some node's K changed (BDF2 restarted): 805 of 2427 after the first; solves taken as BDF2 (c != 0): 1622 of 2428, as backward Euler (c = 0): 806
    max |z - z_floor| at the end 0.000e+00 m
    rock against profile_sp_x1.npy (StreamPower): max |dz| 3.7462e-01 m at s = 63900 m, RMS 2.4305e-02 m
    rock against profile_sp_x0.015625.npy (StreamPower): max |dz| 2.3536e+00 m at s = 63900 m, RMS 1.1941e-01 m
    objective (scripts/68 misfit) on the rock: 2.712110 m

    ... frontend_check.py bare 1 end        (fe_bare_x1_end.out)
    run: 6.7 s; network time at the end 820234.2 yr; outlet z_bl at the end 143.1000 m
    Newton non-convergence warnings: 0
    Newton iterations per step (last solve of the step): max 4, mean 1.82, total 4412; sub-steps per step: max 1, total 2428
    steps where some node's K changed (BDF2 restarted): 801 of 2427 after the first; solves taken as BDF2 (c != 0): 1626 of 2428, as backward Euler (c = 0): 802
    rock against profile_sp_x1.npy (StreamPower): max |dz| 8.0235e-02 m at s = 32700 m, RMS 6.6229e-02 m
    rock against profile_sp_x1_end.npy (StreamPower): max |dz| 8.0235e-02 m at s = 0 m, RMS 1.9309e-02 m
    rock against profile_sp_x0.015625.npy (StreamPower): max |dz| 1.9753e+00 m at s = 63900 m, RMS 8.8485e-02 m
    objective (scripts/68 misfit) on the rock: 2.708348 m

Reference values: StreamPower's rerun (`profile_sp_x1.npy`) 2.711454 m, the 1/64-step reference 2.708758 m.
The `sp_x<k>_end` profiles hold zout at the start of the last step at node 0 (whitewater_check.py writes it so for both
conventions), so their "max |dz| at s = 0 m" is that bookkeeping, not the solve.

Reading: the public front end runs the fit without any Q or K scaling and without a single non-convergence warning
(Newton at most 4 iterations). It is not the same discretization as StreamPower: the solver restarts BDF2 only on the
805 steps where some node's K changed, and takes the other 1622 as BDF2, so it differs from StreamPower's backward
Euler by up to 0.37 m, at the knickpoint near the head (s = 63.9 km), and from the 1/64 reference by up to 2.35 m there
(StreamPower at x1: 1.98 m). The objective moves by 0.0007 m (2.712110 against 2.711454).

## 2. Longer steps (bare rock)

Commands `... frontend_check.py bare <kx> <start|end>`, outputs `fe_bare_x<kx>_<bl>.out`. Objective [m] (reference
2.708758), max |dz| / RMS [m] against the 1/64 reference, wall time, BDF2 restarts (steps whose K changed somewhere, of
the steps after the first):

    step  bl     objective   vs 1/64 max / RMS        run [s]  K changed  BDF2 solves  Newton max/mean
    x1    start  2.712110    2.3536e+00 / 1.1941e-01  6.6      805/2427   1622/2428    4 / 1.82
    x2    start  2.715892    5.4704e+00 / 2.6226e-01  3.8      644/1213    569/1214    5 / 1.95
    x5    start  2.731461    7.3631e+00 / 4.6202e-01  1.7      405/485      80/486     7 / 2.02
    x10   start  2.774184    1.1182e+01 / 8.5177e-01  0.9      228/242      14/243     5 / 2.10
    x1    end    2.708348    1.9753e+00 / 8.8485e-02  6.7      801/2427   1626/2428    4 / 1.82
    x2    end    2.707644    5.4607e+00 / 2.3151e-01  3.7      645/1213    568/1214    5 / 1.95
    x5    end    2.705133    7.3366e+00 / 3.5064e-01  1.4      404/485      81/486     5 / 2.02
    x10   end    2.703660    1.1131e+01 / 6.0643e-01  0.7      228/242      14/243     5 / 2.09

No non-convergence warning and one sub-step per step in every run. Against StreamPower at the same step (start
convention): max |dz| 1.0701e-01 (x2), 9.5306e-02 (x5), 4.3756e-02 m (x10).

Reading: the larger the step, the more steps contain a K change somewhere, and the solver becomes backward Euler: 94 %
of steps at x10. The objectives and errors then sit on top of the backward-Euler ones in the earlier table (BE start
x10: 2.774235, 1.1163e+01 / 8.5295e-01). The whole-network restart on any K change removes BDF2 exactly where a
longer step would want it; at the fit's own step it keeps BDF2 on two thirds of the steps, and the max error at the
head knickpoint is then larger than backward Euler's (2.35 m against 1.98 m), as in the earlier BDF2 runs.

## 3. A veneer over the rock (SandBed, SRLP)

Choices, all mine and PROVISIONAL: the veneer h0 = 0.5 m on the 649 nodes that scripts/68 does not score as on rock
(there the lidar floor is only an upper bound on the rock, so the fit lets the channel be covered; scripts/68 has no
explicit "gravel-mantled" class), bare on its 15 on-rock nodes; floor_scale H = 0.5 m; the closure's Q = 1e-7 A; K
from the rock group at each node's `z_floor`; outlet at the step's start (`bl = start`), at the fit's step (x1).

### (a) No supply at the head

    ... frontend_check.py veneer 1 start 0      (fe_veneer_x1_start_qs0.out)
    veneer: h0 0.5 m on 649 nodes, bare on 15; head Q_s_0 0 m^3/s; for scale, the head's capacity at its starting slope 0.008794: 4.108e-05 m^3/s
    run: 373.1 s; network time at the end 820234.2 yr; outlet z_bl at the end 143.1802 m
    Newton non-convergence warnings: 1, largest imbalance 5.137e-10 m
    Newton iterations per step (last solve of the step): max 3, mean 1.15, total 2783; sub-steps per step: max 17244, total 100438
    steps where some node's K changed (BDF2 restarted): 807 of 2427 after the first; solves taken as BDF2 (c != 0): 109889 of 110713, as backward Euler (c = 0): 824
    veneer, sum of h dx over the nodes [m^2]: start 32450.0, end 0.0
    rock against profile_fe_bare_x1_start.npy: max |dz| 5.9182e-02 m, RMS 1.2941e-02 m, mean 5.8221e-03 m (+ is higher with the veneer)
    rock against profile_sp_x0.015625.npy (StreamPower): max |dz| 2.3025e+00 m at s = 63900 m, RMS 1.1942e-01 m
    objective (scripts/68 misfit) on the rock: 2.712479 m

Every node is stripped to rock by the end (h = 0 everywhere). The run takes 56 times the bare run's wall time, because
the front end's step control (which cannot be turned off from SandBed) halved a step that did not converge and the
following steps grew back only 10 % per sub-step: 100438 sub-steps for 2428 steps, up to 17244 in one step.

For scale, the covered capacity g(h0) k_Qs Q S^(7/6) on the starting profile (SandClosure's SRLP law, scratch
computation): mean over 5 km bins from 1.43e-05 m^3/s at the head to 3.73e-04 to 5.77e-04 m^3/s on the lower 20 km; 455 of
664 faces of the starting profile are flat (S = 0), where it is zero.

### (b) Choosing the head supply: trials (started 02:57 CET)

How the supply is chosen (mine): the value whose run ends with the veneer's sum of h dx closest to its start (32450.0
m^2), from trials a decade apart bracketing the covered capacity above: Q_s_0 = 1e-4, 1e-3, 1e-2 m^3/s.

    ... frontend_check.py veneer 1 start 0.0001   (fe_veneer_x1_start_qs0.0001.out)
    ... frontend_check.py veneer 1 start 0.001    (fe_veneer_x1_start_qs0.001.out)
    ... frontend_check.py veneer 1 start 0.01     (fe_veneer_x1_start_qs0.01.out)

An exploratory run at x10 without supply (`veneer 10 start 0`, output in the scratch folder, not kept) was started
alongside. At 03:28, 31 min in, none of the four had reached its first tenth of steps (the progress line every
tenth); the x1 run without supply took 373 s in all.

At 03:58 CET (60 min for the three trials, 64 min for the x10 run), still none had printed its first tenth. All four
run at 100 % of one core with steady memory, so they are slow rather than hung. They are left running (PIDs 3423990,
3423992, 3423994, 3418741); their `.out` files land in this folder, uncommitted, when they finish. Hypothesis, not
tested: as in (a), Newton fails on some full steps and step control halves them; with sand supplied, the deposit
spreads over the 455 flat faces of the starting profile, where the closure's flux is cut hard to zero at S <= 0 (open
item of step 2), and the halving recurs. A run with the step control's sub-step count printed per step would test it.

First progress, read at 05:21 CET, from `fe_veneer_x1_start_qs0.0001.out` (Q_s_0 = 1e-4 m^3/s):

      step 242/2428: 8586 s, warnings 1, sum h dx 8442.1 m^2, veneer nodes with h < 0.01 m 206

At that pace the run needs about a day in all. A tenth of the way through, the veneer holds 8442.1 of its 32450.0 m^2,
and 206 of its 649 nodes are below 0.01 m (a threshold of mine, for this count only).

All four runs ended before 06:15 CET without finishing: none printed its `run:` line, and the x10 run's shell
reported exit code 143 (SIGTERM, sent from outside; I did not stop any of them). What they left:

      fe_veneer_x1_start_qs0.0001.out:  step 242/2428: 8586 s, warnings 1, sum h dx 8442.1 m^2, veneer nodes with h < 0.01 m 206
      fe_veneer_x1_start_qs0.001.out:   step 242/2428: 9462 s, warnings 1, sum h dx 394526.8 m^2, veneer nodes with h < 0.01 m 0
      fe_veneer_x1_start_qs0.01.out:    no progress line

A tenth of the way in, 1e-4 m^3/s strips the veneer (8442.1 of 32450.0 m^2 left) and 1e-3 m^3/s buries it (394526.8
m^2, 12 times the start). The balanced supply lies between them, on this evidence from the first tenth only. The
partial `.out` files are committed as they stand.

So the veneer demonstration of this section is (a), with no supply: the cover is stripped and the rock it delayed
ends 5.8e-03 m higher on average (largest 5.9e-02 m) than the bare run's. A supply that holds the veneer in balance is
not chosen yet.

## 4. Figure

    /home/awickert/anaconda3/bin/python docs/analysis-door3/whitewater/frontend_figure.py veneer_x1_start_qs0

Output: `frontend_profile.pdf` and `.png`. Upper panel: the 1/64 reference (thick gray), the bare-rock front-end run
at x1 (`profile_fe_bare_x1_start.npy`) and the rock of the veneer run without supply
(`profile_fe_veneer_x1_start_qs0.npy`, dashed), the lidar floor, the wells and the on-rock nodes (the data of the
objective). Lower panel: each run's rock less the reference. The script prints the three objectives (2.708758,
2.712110, 2.712479 m, as above) and runs figcheck at pad_px 5: clean (27 texts, 13 lines and spines tested). The
0.08 m offset of both runs below s = 44 km in the lower panel is the outlet: the runs end with the outlet at the last
step's start (143.1802 m), the reference at its own last start, 1/64 of a step from 143.1 m.

STATUS: COMPLETE (steps 1, 2, 4, 5; step 3 without the balanced supply: its trials were stopped at AW's word, see 5)

## 5. Why the veneer runs took hours, and the fixes (2026-12-09)

The supply trials of 3(b) ran 2.4 h and had reached a tenth of their steps; AW: "These models are designed to run in
seconds to minutes." They were stopped at his word. Two causes, found by instrumenting the first steps
(scratch copies of this script, per-solve Newton measure, iterations and step length):

1. The tolerance. `TOL = 1e-10` m came from whitewater_check.py, a bit-identity check on bare rock with step control
   off. With alluvium, Newton stalls at about 1e-10 m even on 0.1-yr steps, so every step was halved and never grew.
   This script now takes 1e-10 for `bare` only (a verification) and the front end's default (1e-6 m) for `veneer`.
2. The march (src/fluvtree/solvers/engine.py). Each dt ended in a remainder, and the next dt grew from it, so a march
   once halved never recovered. Now a dt ends in two equal steps and the next starts from the chosen length, at most
   twice the last step (BDF2 is stable to 1 + sqrt(2)); commits ef94eff, 12785fb.

Veneer at x1, tol 1e-6, whole run (wall time; sub-steps for 2,428 dt):

    no supply:        original engine 75.7 s, 25,426;  fixed 14.3 s, 2,508
    1e-3 m^3/s:       original engine 116.3 s, 26,289; fixed 24.4 s, 3,227

The process now takes `step_control` (814efcb). Two of the proposals from this demonstration were measured and NOT
adopted (kept on side branches):
- BDF2 restarted only in the rows whose K changed (experiment/local-bdf2-restart, e74e701): error against the 1/64-step
  StreamPower reference, RMS 0.11941 -> 0.12062 m at x1 and 0.85177 -> 0.95739 m at x10.
- The alluvial flux's slope rounded through zero (experiment/smooth-flux-at-flat, 2c798f8): Newton work unchanged
  (5377 against 5186 iterations without supply; 11018 against 11031 at 1e-3 m^3/s).

Open: the first full step of every veneer run fails (Newton measure 2e5 to 3.5e6 m at 338 yr) and is halved about ten
times before it converges; at 1e-3 m^3/s, 193 of 3,420 solves do not converge and are halved.
