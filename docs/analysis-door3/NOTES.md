# Door 3, step 1: rock under alluvium in one implicit solve

STATUS: step 1 COMPLETE; step 2 COMPLETE (see "Step 2" at the end)

Branch feature/door3 (worktree ~/models/FluvTree-door3), from main at 446b3be (v0.1.0). Plan: AW's brief of
2026-12-09; design: docs/DESIGN-coupled-implicit-engine.md. All commands are run from the worktree root with
`PYTHONPATH=src /home/awickert/anaconda3/bin/python`.

## Results, in the order they were taken

### (b, before) Hash of the code path without rock, at 446b3be

`docs/analysis-door3/hash_no_rock.py`: a sand Y network (valley-confined and not) and a single reach that switches
regime, 12 steps each of 3e9 s (BDF2 after the first), hashing every `z` and `b`.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-door3/hash_no_rock.py

Output (`hash_no_rock_before.out`):

    1e60655c3dbf2076e5aca05e6eb5cf98ce9d2ca0dd2f3e6b88a37a665c72796e

### (b, after) The same hash at c791e67, with the rock in the solver

Same command; output (`hash_no_rock_after.out`):

    1e60655c3dbf2076e5aca05e6eb5cf98ce9d2ca0dd2f3e6b88a37a665c72796e

Identical: without `z_floor`, the code path is bit-identical to 446b3be on these runs.

### Jacobian of the new blocks against finite differences

`jacobian_check.py`: the Y network (`common.py`), sand, H = 0.5 m, alluvium drawn uniformly from 0 to 3 H at every
node, K = 1e-8, uplift 1 mm/yr, a BDF2-weighted step (a = 1.5, dt = 1e9 s). Central differences of the residual
with a 1e-4 m step, column by column.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python jacobian_check.py

Output (`jacobian_check.out`):

    alluvium row, by z    max|J - J_fd| / max|J_fd| = 2.58e-08
    alluvium row, by z_r  max|J - J_fd| / max|J_fd| = 6.65e-09
    rock row, by z        max|J - J_fd| / max|J_fd| = 6.67e-09
    rock row, by z_r      max|J - J_fd| / max|J_fd| = 1.20e-09
    entries of J_fd above 1e-9 of the largest |J_fd| that J lacks: 0

The alluvium-by-z block carries the closure's own slope derivative, which the solver takes by a forward difference
(relative step 1e-7), so agreement to about 1e-8 is that difference, not a missing term.

### (a) Bare rock against StreamPower's n = 1 sweep

`bare_rock.py`: the Y network (`common.py`: two heads of 6 nodes at Q = 300 m^3/s, a trunk of 8 at 600, dx = 1 km),
rock at the surface (h = 0), Q_s_0 = 0, K = 1e-9, m = 0.5, uplift 1 mm/yr, H = 0.5 m, Newton tol = 1e-10 m. Start
from a uniform slope of 1e-3.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python bare_rock.py

Output (`bare_rock.out`):

    steady state, dt = 1e12 s x 800 (BDF2 for the coupled solve)
      max |z_coupled - z_sweep|           = 8.953e-13 m
      max |z_coupled - z_r|               = 0.000e+00 m
      max rel. |S - U/(K Q^m)| in reaches = 1.654e-13
      Newton iterations per step: max 2, last 0
    transient from S = 1e-3, T = 2e+11 s
      dt = 2.0e+10 s: max|z - z_sweep|  backward Euler 8.882e-15 m,  BDF2 4.871e-02 m;  max|z - z_ref|  sweep 5.623e-02 m,  BDF2 1.077e-02 m
      dt = 1.0e+10 s: max|z - z_sweep|  backward Euler 3.020e-14 m,  BDF2 2.812e-02 m;  max|z - z_ref|  sweep 2.967e-02 m,  BDF2 2.754e-03 m
      dt = 5.0e+09 s: max|z - z_sweep|  backward Euler 2.487e-14 m,  BDF2 1.498e-02 m;  max|z - z_ref|  sweep 1.524e-02 m,  BDF2 6.171e-04 m
      largest change of z over T (reference): 2.843 m

Reading: the steady states agree to 9e-13 m and match the closed form to 2e-13. In the transient, the coupled
solve stepped as backward Euler (its history dropped before every step, test-only) is the same discretization as
the sweep and agrees to 3e-14 m. With BDF2, its default, it differs from the sweep by the sweep's own first-order
error, which halves with dt; against a sweep at T/5120 (`z_ref`), BDF2's error falls by about 4 per halving.
The alluvium stays exactly zero: z - z_r = 0.

### (b) Thick cover against the one-field FiniteVolumeSolver

`thick_cover.py`: the Y network, sand, Q_s_0 = 0.05 m^3/s at each head, valley-confined, 12 steps of 3e9 s (BDF2
after the first), tol 1e-10 m; rock a uniform h0 below the bed, K = 1e-9, H = 0.5 m, no uplift.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python thick_cover.py

Output (`thick_cover.out`):

    one-field run: largest bed change 4.6713 m
    h0 =  1000.0 m (  2000 H): max|z - z_one_field| = 3.553e-15 m, rock lowered by at most 0.000e+00 m, thinnest alluvium at the end 995.329 m
    h0 =    10.0 m (    20 H): max|z - z_one_field| = 3.860e-05 m, rock lowered by at most 9.368e-06 m, thinnest alluvium at the end 5.329 m
    h0 =     5.0 m (    10 H): max|z - z_one_field| = 4.205e-01 m, rock lowered by at most 9.572e-02 m, thinnest alluvium at the end 0.845 m

Reading: with the cover 1 and the exposure 0 in floating point (h0 = 2000 H), the coupled solve reproduces the
one-field solver to 4e-15 m. At 20 H and 10 H the bed degrades by up to 4.7 m towards the rock, so those runs are
not thick everywhere by the end, and they part from the one-field run as the cover there departs from 1.

### (c) A mixed reach: alluvial upstream, bare rock downstream

`mixed_reach.py`: one reach of 20 nodes, dx = 1 km, Q = 300 m^3/s, B = 400 m, initial slope 1e-3; h = 3 m (6 H) on
the upper half and 0 on the lower half; the head fed at the capacity of S0 = 1e-3; a sediment source of 1 mm/yr of
bed everywhere; K = 1e-9, m = 0.5, uplift 0.5 mm/yr, H = 0.5 m. 60 steps of 3e9 s, BDF2 at constant dt (the first
step backward Euler), tol 1e-10 m.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python mixed_reach.py

Output (`mixed_reach.out`):

    supply 8.8258e-02 m3/s, sediment source 1.6508e-04 m3/s, outflow at the end 8.8440e-02 m3/s
    Newton iterations per step: max 6, mean 3.43; non-convergence warnings: 0
    largest |a A1 - b A0 + c A-1 - dt (in - out + src)| / (dt in) = 6.368e-16
    alluvium stored: start 7.8000e+06 m3, end 1.0480e+07 m3
    h at the end [m], head to outlet:
      3.478 3.477 3.476 3.475 3.475 3.474 3.473 3.472 3.471 3.469 0.873 0.807 0.736 0.660 0.581 0.501 0.427 0.364 0.320 0.298
    min h 2.978e-01 m; rock incised at most 2.5277 m net of uplift (uplift alone 2.8571 m)

Reading: Newton converges on every step, in at most 6 iterations. The alluvium spreads over the bare rock to the
outlet (h 0.30 to 0.87 m there at the end), which is the transition the cover ramp exists to pass smoothly. The
stored alluvium A changes, step by step, by what the step's own BDF2 identity says it should, to 6e-16 of the supply;
"rock incised" is the rock's lowering below where uplift alone would put it (largest 2.53 m). This check is close to
an identity in the flux form, since the face fluxes cancel between cells: it confirms that the cover enters each
face once, that eroded rock adds nothing to the alluvium, and that the rock row moves the surface without changing
A, rather than testing transport.

## Provisional physics choices (each in one place in src/fluvtree/solvers/finite_volume.py)

- Cover on each face: g(h) = 1 - exp(-h/H) of the upstream cell, not clipped at h = 0 (`_cover`). Heads are not
  covered: they carry the supply.
- Rock row: dz_r/dt = U - K Q^m S exp(-h/H), n = 1, node discharge Q, S the channel slope of the surface z on the
  node's downstream face (`_rock_rate`). Linear in S, as StreamPower, so an adverse surface slope raises rock.
- Coupling: the alluvium row conserves L (V(z) - V(z_r)), so rock that moves carries the surface with it and h
  changes only through the faces and the source (`_conserved`).
- Eroded rock leaves as fines: E is in the rock row only (comment block "Rock under the alluvium").
- rock_K = 0 (the default) is a fixed floor. H is one value (`floor_scale`), K a scalar or per segment.
- Uplift is an `evolve` argument applied to the rock row, and allowed only with rock.

## Not verified

- No test-suite run (not asked for this step) and no new tests in tests/.
- Hydraulics with rock is refused (NotImplementedError); a non-rectangular valley geometry with rock is not exercised.
- BDF2 positivity of h: not seen in these runs (min h 0.30 m in (c)), not guarded.
- `step_control=True` with rock (default) is exercised only in (b); (a) and (c) use fixed steps.
- The fastscapelib Whitewater V2 profile check of the design note is not done.

# Step 2: downhill-only incision, h >= 0 under BDF2, tests, the front end

STATUS: COMPLETE (results below, in the order taken)

Brief of 2026-12-09 (second part). Same conventions as step 1; results are added as they are taken.

### (1) Incision only on downhill slopes (commit 25c11d7)

The rock row is now `dz_r/dt = U - K Q^m S+ exp(-h/H)`, `S+` the positive part of the surface slope, rounded
over `|S| < eps` by `(S + eps)^2 / (4 eps)` (the form of `evolving_channel._band_max`), C1 and exact outside.
Band: `eps = rock_slope_band * H / dx` with `rock_slope_band = 0.01` (a class attribute), the slope of one
hundredth of a cover scale over the face: 5e-6 for H = 0.5 m and dx = 1 km. (A choice of mine, for AW.)

`downhill.py`: (i) the Y network of `jacobian_check.py`, with the trunk's faces set to S / eps = 0.4, -0.6, 0,
200, -200, 1, -0.98; central differences with a 1e-6 m step. (ii) One reach of 12 nodes, rock stepping up 5 m at
x = 8 km, bare on the sill and H of alluvium upstream, so the surface rises 3.5 m into the sill; no supply, no
uplift, one backward-Euler step of 3e8 s, K = 1e-8; with the downhill-only rule and with incision linear in S
(the rule before, by replacing `_positive_part` with the identity for this run).

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python downhill.py

Output (`downhill.out`):

    trunk slopes S / eps: 0.40 -0.60 0.00 200.00 -200.00 1.00 -0.98 200.00
    rock row, by z        max|J - J_fd| / max|J_fd| = 2.50e-06
    rock row, by z_r      max|J - J_fd| / max|J_fd| = 9.51e-10
    rock rows of the three trunk nodes inside the band: max|J - J_fd| / max|J_fd| = 7.02e-11
      largest rock-by-z difference at rock row 17 (S / eps = 1.00), column 17: J 7.236050e-11, J_fd 7.235868e-11
    entries of J_fd above 1e-9 of the largest |J_fd| that J lacks: 2 at (row, column) [(14, 15), (15, 14)] ; S / eps of those rows' faces: [0.0, 200.0]
    surface slope into the sill at the start (node 7): -3.500e-03
    downhill only:         rock change, node 7: +0.0000e+00 m; largest rise anywhere +0.0000e+00 m; surface slope into the sill after -1.651e-03; Newton iterations 7, warnings 0
    incision linear in S:  rock change, node 7: +8.6786e-04 m; largest rise anywhere +8.6786e-04 m; surface slope into the sill after -1.650e-03; Newton iterations 7, warnings 0

Reading: the rock rows agree with finite differences, inside the band to 7e-11. The largest difference, 2.5e-6
of the block, is at the node sitting on the band's edge (S = eps), where the second derivative jumps and the
central difference straddles it (expected size: the step in S, 1e-9, times 1 / (2 eps), over 4, about 3e-5 of
the entry; seen 2.5e-5). The two entries J lacks are in the alluvium rows of the face at S = 0 exactly, where the
closure's flux is cut to zero below S = 0 (the existing "no sediment up an adverse slope" rule, not the rock row).
Over the sill, the rule before raised the rock at the pond's last node by 8.7e-4 m in one step; the rock now
stays where it is (change 0 exactly; it lies outside the band).

### (2) h >= 0 under BDF2 (commit 16a873b)

`bdf2_bound.py`: one reach of 20 nodes, uniform alluvium h0 on a fixed rock floor (K = 0), no supply, so the
alluvium is stripped to the rock; 8 steps (Euler, then BDF2), no step control, tol 1e-10 m. Run once with
`finite_volume.py` at 25c11d7 (stashed, then restored) and once with the safeguard.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python bdf2_bound.py

Without the safeguard (`bdf2_bound_before.out`):

    h0 [m]  dt [s]   min h after each step [m]  (warnings)
    1  1e+09  1.48e-03 -5.92e+00 -8.20e+00 -8.93e+00 -9.17e+00 -9.25e+00 -9.28e+00 -9.29e+00  (0)
    1  3e+09  4.91e-04 -3.97e+00 -5.39e+00 -5.85e+00 -6.01e+00 -6.06e+00 -6.08e+00 -6.08e+00  (1)
    1  1e+10  1.47e-04 -6.55e+00 -8.78e+00 -9.52e+00 -9.76e+00 -9.84e+00 -9.87e+00 -9.88e+00  (0)
    1  3e+10  4.91e-05 -6.61e+00 -8.84e+00 -9.58e+00 -9.82e+00 -9.91e+00 -9.93e+00 -9.94e+00  (0)
    2  1e+09  2.96e-03 -2.58e+00 -4.21e+00 -4.73e+00 -4.91e+00 -4.96e+00 -4.98e+00 -4.99e+00  (1)
    2  3e+09  9.84e-04 -1.14e+01 -1.58e+01 -1.72e+01 -1.77e+01 -1.79e+01 -1.79e+01 -1.80e+01  (0)
    2  1e+10  2.95e-04 -1.18e+01 -1.61e+01 -1.76e+01 -1.81e+01 -1.82e+01 -1.83e+01 -1.83e+01  (0)
    2  3e+10  9.82e-05 -1.19e+01 -1.63e+01 -1.77e+01 -1.82e+01 -1.83e+01 -1.84e+01 -1.84e+01  (0)
    3  1e+09  4.47e-03 -1.36e-02 -1.79e-03 1.22e-07 3.16e-09 -1.65e-02 -2.39e-02 -2.64e-02  (1)
    3  3e+09  1.48e-03 -9.50e-04 -2.49e-04 4.54e-09 9.82e-11 -1.28e-10 -3.25e-10 -1.00e-12  (1)
    3  1e+10  4.42e-04 -1.74e+01 -2.36e+01 -2.57e+01 -2.64e+01 -2.66e+01 -2.67e+01 -2.67e+01  (0)
    3  3e+10  1.47e-04 -1.76e+01 -2.38e+01 -2.58e+01 -2.65e+01 -2.68e+01 -2.68e+01 -2.69e+01  (0)

With it (`bdf2_bound_after.out`):

    h0 [m]  dt [s]   min h after each step [m]  (warnings)
    1  1e+09  1.48e-03 2.17e-06 3.19e-09 4.70e-12 7.11e-15 0.00e+00 0.00e+00 -4.44e-16  (0)
    1  3e+09  4.91e-04 2.41e-07 1.18e-10 5.68e-14 0.00e+00 -8.88e-16 -4.44e-16 0.00e+00  (0)
    1  1e+10  1.47e-04 2.17e-08 3.19e-12 0.00e+00 -1.78e-15 -4.44e-16 0.00e+00 0.00e+00  (0)
    1  3e+10  4.91e-05 2.41e-09 1.17e-13 0.00e+00 -8.88e-16 0.00e+00 0.00e+00 0.00e+00  (0)
    2  1e+09  2.96e-03 4.36e-06 6.41e-09 9.43e-12 1.42e-14 0.00e+00 0.00e+00 -4.44e-16  (0)
    2  3e+09  9.84e-04 4.83e-07 2.37e-10 1.17e-13 0.00e+00 0.00e+00 -4.44e-16 0.00e+00  (0)
    2  1e+10  2.95e-04 4.34e-08 6.39e-12 0.00e+00 0.00e+00 -4.44e-16 0.00e+00 0.00e+00  (0)
    2  3e+10  9.82e-05 4.82e-09 2.38e-13 0.00e+00 -8.88e-16 0.00e+00 0.00e+00 0.00e+00  (0)
    3  1e+09  4.47e-03 6.57e-06 9.66e-09 1.42e-11 2.13e-14 0.00e+00 0.00e+00 -4.44e-16  (0)
    3  3e+09  1.48e-03 7.25e-07 3.56e-10 1.74e-13 0.00e+00 -6.91e-14 -8.73e-16 0.00e+00  (0)
    3  1e+10  4.42e-04 6.51e-08 9.60e-12 0.00e+00 0.00e+00 -2.75e-15 -1.18e-18 0.00e+00  (0)
    3  3e+10  1.47e-04 7.23e-09 3.55e-13 0.00e+00 -2.07e-15 -2.28e-17 0.00e+00 0.00e+00  (0)

Reading: BDF2 alone drove h to as low as -27 m (the cell digs a hole whose downstream face is adverse and so
carries nothing; the cover is not clipped). With the safeguard, the thinnest alluvium is -6.9e-14 m (rounding of
a node at zero) and no step warns; before, four of twelve runs had a non-converged step. The safeguard follows
DiffusionSolver: the alluvium row of a node that BDF2 leaves with h < 0 is stepped as backward Euler, the set
growing within a step. One departure: the step is solved again from its start, not from the BDF2 result, and
also when the BDF2 solve did not converge. Re-solving from the BDF2 result, or only after a converged BDF2 solve,
left non-converged steps with h = -0.171 m and -3.98 m in this table (scratch runs, not kept).

The step-1 checks give byte-identical output after both changes (`bare_rock.py`, `mixed_reach.py`,
`thick_cover.py`, diffed against their `.out` files).

### (3) Tests (commits 503c59e, 02cfc99): tests/test_rock_under_alluvium.py, default tier

Eight tests, 0.53 s together (`--durations`: the slowest 0.12 s). Each reads the quantity its mechanism sets
(module docstring). The no-rock hash is that of `hash_no_rock.py`, pinned as recorded at 446b3be and c791e67.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python -m pytest -q tests/test_rock_under_alluvium.py
    8 passed in 0.53s

Each fails with its mechanism reverted (`bite_tests.py`: one change at a time to a saved copy of
`finite_volume.py`, the named tests run, the file restored; `git status --short src` empty afterwards):

    cover 1 at every h (bare rock passes alluvium)               2 failed, 1 warning in 0.71s
    no exposure factor (thick cover incises)                     1 failed in 0.35s
    derivative step of the flux changed (path without rock)      1 failed in 0.36s
    alluvium row stores V(z), not V(z) - V(z_r)                  1 failed in 0.35s
    receiver term of the rock row dropped from J                 1 failed in 0.34s
    incision linear in S (the rule before)                       1 failed in 0.33s
    Jacobian in the band: the hard positive part's derivative    1 failed in 0.36s
    no BDF2 safeguard                                            1 failed in 0.42s

### (4a) The rock law's own discharge, and base level in time (coordinator's additions; commits 1af5d5c, ffae34f, f9808c0, and the test of the next commit)

From the Whitewater check (`whitewater/NOTES.md`, d5514f4): with Q set to drainage area, bare rock still evaluated
the sand closure at that "discharge" and Newton stalled; and a z_bl changed between calls restarts BDF2.

- `FiniteVolumeSolver(rock_discharge="Q")`: the segment field the rock law takes as its Q; `"A"` for a law fitted
  on drainage area. Read with K at every `evolve` (`_read_rock_law`), so K may be reset between steps.
- `evolve(base_level=f)`: z_bl as a function of the network's time, taken at each step's end, written to the
  network's `z_bl`, and recorded as the z_bl the history was taken under, so the next call does not restart BDF2.

`area_and_base_level.py`: one reach, 100 nodes, dx = 150 m, A from 1e6 to 8.3e8 m^2, bare rock, slope 1e-2 with
20 m undulations (the slope touches zero), K = 1e-14, m = 0.45, base level falling 2 mm/yr, 100 steps of 1e10 s.

    cd docs/analysis-door3 && PYTHONPATH=../../src /home/awickert/anaconda3/bin/python area_and_base_level.py

Output (`area_and_base_level.out`):

    (a) Q = A, rock law on Q           non-convergence warnings  96; Newton iterations max 33, mean 5.97
    (a) Q = 1e-7 A, rock law on A      non-convergence warnings   0; Newton iterations max 2, mean 1.90
    (b) dt = 4e+10 s: max|z - z_ref|  z_bl between calls (Euler) 3.408e-01 m,  base_level (BDF2) 2.000e-02 m
    (b) dt = 2e+10 s: max|z - z_ref|  z_bl between calls (Euler) 1.715e-01 m,  base_level (BDF2) 4.990e-03 m
    (b) dt = 1e+10 s: max|z - z_ref|  z_bl between calls (Euler) 8.606e-02 m,  base_level (BDF2) 1.246e-03 m
        largest change of z over T: 27.388 m

Reading: (a) reproduces the stall in a small case: with Q = A for both the closure and the rock law, 96
non-convergence warnings in 100 steps; with the closure on its own discharge and the rock law on A, none. With
10 m undulations (slope 5e-3 to 1.5e-2) neither setup warns (scratch run), so the stall needs faces near S = 0,
where the closure's flux is switched off; I take that as consistent with the Whitewater diagnosis, not as proven.
(b) With z_bl set between calls every step is backward Euler, and the error halves with dt; with `base_level`
BDF2 is kept and the error falls by 4.0 and 4.0 per halving.

Tests (default tier): `test_rock_law_on_drainage_area_is_stream_power` (backward Euler, base level falling, the
rock law on A against StreamPower given Q = A, 10 m undulations so no slope is in the band, < 1e-9 m and no
warning), `test_whitewater_like_reach_converges_with_the_rock_law_on_area` (20 m undulations, 100 BDF2 steps, no
warning, rock cut more than 10 m), `test_base_level_in_time_keeps_the_bdf2_history` (three calls of one step are
one call of three steps, to the bit). `bite_tests.py` now holds ten cases (output in `bite_tests.out`):

    cover 1 at every h (bare rock passes alluvium)               2 failed, 1 warning in 0.70s
    no exposure factor (thick cover incises)                     1 failed in 0.34s
    derivative step of the flux changed (path without rock)      1 failed in 0.36s
    alluvium row stores V(z), not V(z) - V(z_r)                  1 failed in 0.34s
    receiver term of the rock row dropped from J                 1 failed in 0.37s
    incision linear in S (the rule before)                       1 failed in 0.35s
    Jacobian in the band: the hard positive part's derivative    1 failed in 0.34s
    rock law on the closure's discharge, rock_discharge ignored  2 failed in 0.45s
    base_level's z_bl not taken as the history's                 1 failed in 0.34s
    no BDF2 safeguard                                            1 failed in 0.38s

Open, as the coordinator asked: K evaluated inside the step (K from the rock unit at the current z_r, as the
Whitewater fit has it) is not done; K is read once per `evolve`, at the start-of-step rock.

### (4) The thin front end (commits c6667a8, d4f978b, fdb1f3b, 48e0d17)

`DiffusionProcess`, `GravelBed` and `SandBed` take `rock_K` (scalar, per segment, or a function of x; 0 a fixed
floor), `rock_m`, `rock_discharge`, `floor_scale` (H, required with rock) and `base_level`. Given `rock_K`, the
process builds `FiniteVolumeSolver(valley_confined=..., floor_scale, rock_K, rock_m, rock_discharge)`, with
`valley_confined=False` too (it used to go to DiffusionSolver; it still does without rock, and still warns);
`uplift` goes to the rock row and `source_sink` to the alluvium; `rock_K` is broadcast onto the network at every
`step`, so resetting the attribute between steps takes effect. `width_mode`, `backwater`, `niter` and
`gravel_attrition` are refused with rock. `base_level` works on any FiniteVolumeSolver path under normal flow,
and is refused on DiffusionSolver. `FixedBed` and `StreamPower` are unchanged; their module docstrings now say
how the coupled form relates.

A defect found on the way, and fixed (c6667a8): resetting `rock_K` to 0 between steps left the rock moving by a
third of its last step (0.058 m on the test's heads), BDF2's history of the problem before the reset. A change of
the rock's K, its discharge field or uplift now restarts BDF2, as a changed alluvium source already did. Cost
for the Whitewater fit: every step in which some node's K changes (its rock crosses a unit contact) is taken as
backward Euler over the whole network.

Tests added (default tier): the route to FiniteVolumeSolver, confined and not; bare rock through `SandBed` with
`uplift` reaching StreamPower's steady state (< 1e-9 m); `rock_K` reset to 0 on the heads freezing their rock
exactly while the trunk keeps cutting. All fourteen tests of the file: 0.92 s, the slowest 0.23 s.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python -m pytest -q tests/test_rock_under_alluvium.py
    14 passed in 0.92s

`bite_tests.py` (fourteen cases now, the front end's in `alluvial.py`), `bite_tests.out`:

    cover 1 at every h (bare rock passes alluvium)               2 failed, 1 warning in 0.70s
    no exposure factor (thick cover incises)                     1 failed in 0.34s
    derivative step of the flux changed (path without rock)      1 failed in 0.36s
    alluvium row stores V(z), not V(z) - V(z_r)                  1 failed in 0.35s
    receiver term of the rock row dropped from J                 1 failed in 0.34s
    incision linear in S (the rule before)                       1 failed in 0.36s
    Jacobian in the band: the hard positive part's derivative    1 failed in 0.34s
    rock law on the closure's discharge, rock_discharge ignored  2 failed in 0.44s
    base_level's z_bl not taken as the history's                 1 failed in 0.36s
    no BDF2 safeguard                                            1 failed in 0.37s
    restart on a changed rock law: the alluvium's source alone   1 failed in 0.35s
    front end: rock not routed to the FiniteVolumeSolver         1 failed in 0.33s
    front end: uplift into the alluvium's source                 1 failed in 7.75s
    front end: rock_K not read at every step                     1 failed in 0.35s

### (7) What each solver holds (AW's structure question)

`structure_count.py` sorts every non-blank line of each solver module, by function, into (a) input to a Newton
solve: residual terms, their Jacobians, fields read and boundary rules; (b) the solver's own time stepping,
iteration, step control and history; (c) diagnostics and output. The assignment of each function is mine and
listed in the script; mixed functions are named in its docstring.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-door3/structure_count.py

Output (`structure_count.out`):

    finite_volume.py     non-blank   825: (a)   419 (51 %)  (b)   208 (25 %)  (c)   55  other  143
    diffusion.py         non-blank  1014: (a)   597 (59 %)  (b)   240 (24 %)  (c)   57  other  120
    advection.py         non-blank   145: (a)    83 (57 %)  (b)    21 (14 %)  (c)    0  other   41
    evolving_channel.py  non-blank  6160: (a)  4538 (74 %)  (b)   893 (14 %)  (c)   65  other  664

| solver | non-blank lines | (a) rules, fields, boundaries | (b) own stepping and iteration | (c) output | other |
|---|---|---|---|---|---|
| FiniteVolumeSolver | 825 | 419 (51 %) | 208 (25 %) | 55 | 143 |
| DiffusionSolver | 1014 | 597 (59 %) | 240 (24 %) | 57 | 120 |
| advection sweep | 145 | 83 (57 %) | 21 (14 %) | 0 | 41 |
| EvolvingChannelSolver | 6160 | 4538 (74 %) | 893 (14 %) | 65 | 664 |

Reading (measurement first, then a hypothesis for AW): about 1360 lines across the four are each solver's own
stepping, damped Newton or Picard loop, step halving, BDF2 history and restarts, and bound safeguards; the BDF2
weights already live once in `base.py`, but the Newton loop with its damping, the history, the per-node Euler
fallback and the restart are written separately in FiniteVolumeSolver and DiffusionSolver, and
EvolvingChannelSolver has its own part-marching and Newton. A central engine would take those (b) lines once and
leave each solver as its (a): the larger share in every one. In FiniteVolumeSolver, the rock added this session
sits almost wholly in (a) (`_read_rock`, `_rock_rate`, `_cover`, `_covered_fluxes`, `_residual_rock`,
`_jacobian_rock`); what it added to (b) is the per-node Euler fallback (18 lines, comments included) and the base-level timing. No
restructure made.

### (6) Both tiers and pyflakes, at 3341dfc

    PYTHONPATH=src /home/awickert/anaconda3/bin/python tests/run_tests.py -j 4
    every file (tier default): 1208 passed, 0 failed, 0 skipped or expected to fail, in 136 s (88 files, 93 jobs, 4 workers)

    PYTHONPATH=src /home/awickert/anaconda3/bin/python tests/run_tests.py long -j 4
    long (tier long): 43 passed, 0 failed, 0 skipped or expected to fail, in 270 s (88 files, 43 jobs, 4 workers)

    PYTHONPATH=src /home/awickert/anaconda3/bin/python -m pyflakes src tests

pyflakes: 14 messages, the same 14 as at 2336c48 (`git archive 2336c48 src tests`, same command); none in a file
changed here. After the tiers, one comment in `finite_volume.py` was reworded (no code change).

## Open after step 2

- K evaluated inside the step (from the rock unit at the current z_r): not done; K is read per `evolve`, and a
  change of K restarts BDF2 for the whole network for one step.
- The alluvial flux is still cut hard to zero at S <= 0 (its Jacobian misses the two entries of a face at S = 0
  exactly, `downhill.out`); the stall with area as Q needed faces near S = 0.
- FiniteVolumeSolver exposes no per-node step weights (DiffusionSolver's `step_weights`), so a budget kept from
  outside does not close on a step where the Euler fallback acted.
- Not exercised: rock with a non-rectangular valley geometry, with hydraulics (refused), `step_control=True`
  together with the Euler fallback, and the Whitewater V2 profile through the new front end.

STATUS: COMPLETE (step 2)
