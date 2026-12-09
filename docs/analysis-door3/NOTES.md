# Door 3, step 1: rock under alluvium in one implicit solve

STATUS: step 1 COMPLETE; step 2 IN PROGRESS (see "Step 2" at the end)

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

STATUS: IN PROGRESS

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
