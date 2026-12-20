# Backwater with the hydraulic radius, without a floodplain

**COMPLETE** (2026-12-10). Branch `feature/backwater-hydraulic-radius` from `main` b1d4be3, worktree
`~/models/FluvTree-backwater-rh`.

## Sources read

- `src/fluvtree/processes/alluvial.py`: the refusal (`DiffusionProcess.__init__`), and the defaults of
  `GravelBed`/`SandBed`: `hydraulic_radius=None` becomes `valley_confined and (not backwater or floodplain)`, so
  backwater without a floodplain defaults to the depth today.
- `src/fluvtree/hydraulics.py`: `GraduallyVariedFlow._section`, `_self_formed_excess`, `step_equations`;
  `CompoundChannelFlow.compound_section` (the precedent: given channel width, `R_c = b h / (b + 2 h)`).
- `src/fluvtree/closures/base.py`, `gravel.py`, `sand.py`: `friction_slope_self_formed`, `_rh_*`.
- `src/fluvtree/solvers/finite_volume.py`: `_coupled_system`, `_coupled_rock_system`, `_capacity_flux`.
- `docs/ENHANCEMENT-hydraulic-radius.md`, lines 60-90: "Not built: the hydraulic radius under backwater. A
  self-formed section at a given depth needs its width and friction slope solved together, and below the floor the
  answer depends on the rule above; with the provisional rule the section relation is not single-valued."

## Why the combination was refused

What the single-section backwater does for width with the depth-based closure
(`GraduallyVariedFlow._section`): at a section of depth `h` the self-formed channel is the one whose banks sit at
their threshold, `h S = channel_depth(1)`, so `S_self = channel_depth(1) / h`
(`TransportClosure.friction_slope_self_formed`), a function of `h` alone, and its width is
`b_self = channel_width(Q, S_self)`. The width is then `min(b_self, B)` (spread over the cell by `half_range`), or an
engineered width; where it is not `b_self` the friction slope is the fixed-width one at that width and depth. So the
channel is self-formed, limited by the valley, and found from the solved depth, node by node.

What breaks with the hydraulic radius: the banks hold the hydraulic radius, `R(b, h) S = channel_depth(1)`, and `R`
depends on the width, so `S_self` is no longer a function of `h` alone: width, depth and slope are implicit in each
other and in `Q`. `friction_slope_self_formed(h)` would return the wrong slope (the depth-based one).

Worse, the self-formed depth is not monotone in the slope. Measured (scratchpad `proto.py`, gravel `D = 0.03 m`,
`Q = 100 m3/s`, `h_self(S) = flow_depth_fixed_width(Q, S, channel_width(Q, S))`):

    S         h_self [m]
    1.04e-03  4.502
    2.26e-03  1.397
    4.90e-03  0.607
    ... and below the floor (S_floor = 1.1996e-03):
    4.80e-04  3.088
    1.00e-05  0.884

Above the floor slope (`Q > Q_min(S)`), `h_self` falls with `S`; below it, where the width is held at `4 R*` (the
provisional floor rule of ENHANCEMENT-hydraulic-radius.md), it rises with `S`. So `h_self` has a maximum
`h_max(Q) = 2 R*(S_floor)` at the floor slope; for `h < h_max` there are two self-formed channels at the same depth
and discharge, and for `h > h_max` none. A backwater is exactly where `h` rises past it (deep standing water). This is
the "not single-valued" of ENHANCEMENT-hydraulic-radius.md, made concrete.

## The self-formed section at a given depth, solved in closed form

From the bank threshold `R = c1 / S` (`c1 = channel_depth(1)`), the rectangle `R = b h / (b + 2 h)` and the
resistance law `Q = K S**0.5 R**(2/3) b h` (`K` the closure's `_resistance_coefficient`), with `eps = 1 - R / h`:

    eps (1 - eps)**(-7/6) = beta,    beta = 2 K c1**0.5 h**(13/6) / Q,

then `R = h (1 - eps)`, `S = c1 / R`, `b = 2 R / eps`. The left side rises monotonically from 0 to `2**(1/6)` as
`eps` goes from 0 to 1/2 (`b = 4 R`, the floor), so on the branch above the floor the root is unique: one scalar
Newton iteration in `ln eps` per node. Checked against the closure's own normal-flow channel
(`channel_width`, `flow_depth_fixed_width`) at five slopes for gravel and sand: slope and width recovered to
relative 1e-15 (largest 1.4e-15, sand width at S = 0.02). Only the two hooks of the hydraulic-radius form are used,
so it holds for any closure written on them.

## What was built

1. `TransportClosure.self_formed_at_depth(Q, h)` (closures/base.py, commit 1f4e134): `(S, b)` of the self-formed
   channel at depth `h`. On the depth: `friction_slope_self_formed(h)` and `channel_width(Q, S)`, the same operations
   as before. On the hydraulic radius: the closed form above, and beyond the floor depth the rule below.
2. `GraduallyVariedFlow._section` and `_self_formed_excess` take it (5376f48). Nothing else in the section changes: the
   valley limit, the cell-scale spread (`half_range`), the engineered width, and the fixed-width friction slope (on
   the hydraulic radius already, `_rh_friction_slope`) are as they were.
3. The refusal in `DiffusionProcess.__init__` is removed (2423533). The width is neither iterated nor carried as an
   unknown: at each depth the slope and width are a closed-form function of `(Q, h)` (one scalar Newton in `ln eps`,
   converged to 1e-15), so the coupled system keeps its unknowns `(z, h)` and its Jacobian its sparsity; `dS_f/dh` and
   `dQs/dh` come from the same forward differences as before.

Bit-identity where the new path is not used: a snapshot script (scratchpad `snapshot.py`: sand backwater wall-bound
and self-formed on the depth, sand with a floodplain on the hydraulic radius, sand under normal flow on the hydraulic
radius; 5 steps of 10 yr) gave `np.array_equal` True for every bed and depth array before and after commit 5376f48.

## Proposals for AW

- **P1. Deeper than the floor channel: keep the floor channel's width.** No self-formed channel on the hydraulic
  radius is deeper than `h_max(Q) = (2**(-5/6) Q / (K c1**0.5))**(6/13)` (gravel D = 30 mm, Q = 100 m3/s: 4.902 m;
  sand of the scratchpad check: 7.014 m). A section deeper than that keeps `b_floor = 2 h_max` (9.805 m and 14.028 m
  there), and its friction slope is the fixed-width one at that width and depth. Continuous in value at `h_max`
  (measured: S 1.19957032e-03 at h_max(1 - 1e-9), 1.19957031e-03 at h_max(1 + 1e-9)); the slope `dS/dh` jumps from
  zero to negative there. The alternative is to refuse the run, or to carry the width as a state (the evolving
  channel).
- **P2. The branch above the floor.** For `h < h_max` there are two self-formed channels at the same depth; the
  section takes the one above the floor (the one normal flow takes wherever `Q > Q_min(S)`). Consequence, measured
  (scratchpad `floor_gap.py`, gravel D = 30 mm, Q = 100 m3/s, uniform reach, normal outlet): where the bed slope is
  below the floor slope (1.19957e-03), the backwater section is not the normal-flow channel:

      S=0.0011 normal flow: b=10.692 h=4.6495 Qs=0.0003879 | backwater, normal outlet: b=9.805 h=5.0645 S_f=0.0011 Qs=0.0003646
      S=0.0008 normal flow: b=14.701 h=3.9008 Qs=0         | backwater, normal outlet: b=9.805 h=5.7149 S_f=0.0008 Qs=0

  The two agree everywhere above the floor. Making them agree below it too would mean changing the normal-flow
  floor rule (width held at `4 R*(S)`, which widens as the slope falls) to P1's (width held at the floor channel's,
  `4 R*(S_floor(Q))`); that changes existing normal-flow results below the floor, so it is AW's call and not done.
- **P3. Default.** `hydraulic_radius` stays `False` by default under backwater without a floodplain (bit-identical
  to today); it is on only when asked for. Turning it on by default would change every backwater run.
- **P4. Iteration constants**: the scalar Newton in `ln eps` stops at a change of 1e-15 or 60 iterations, from a
  start above the root (it descends monotonically, the function being convex and increasing).

## Checks (scratchpad `measure.py`)

(a) Wide and shallow: the rh and depth backwater over the same bed (sand D = 0.5 mm, n = 0.03, tau_crit_bank = 5 Pa,
self-formed in a 1e7-m valley, 40 nodes at 500 m), water level 0.5 or 2 m above the outlet's normal surface. The
difference falls in proportion to `h / b` (quadrupling Q at fixed slope quarters `h / b`):

    Q=100 S=0.005 wl+0.5: max h/b 0.000186 | max rel dh 0.000857 dS_f 0.00122 db 0.00105 dQs 0.000728 | (dh/h)/(h/b) max 19.3
    Q=400 S=0.005 wl+0.5: max h/b 4.64e-05 | max rel dh 0.000214 dS_f 0.000305 db 0.000263 dQs 0.000182 | (dh/h)/(h/b) max 19.3
    Q=1600 S=0.005 wl+0.5: max h/b 1.16e-05 | max rel dh 5.36e-05 dS_f 7.63e-05 db 6.58e-05 dQs 4.56e-05 | (dh/h)/(h/b) max 19.3
    Q=1600 S=0.005 wl+2: max h/b 3.13e-05 | max rel dh 0.000401 dS_f 0.000338 db 0.000457 dQs 0.000344 | (dh/h)/(h/b) max 13.8

(b) Normal outlet, uniform reach, rh backwater against rh normal flow (depth, friction slope, width, and the
section's capacity against the normal-flow solver's face flux on the same bed):

    sand self   b=482.24 h=0.3064: max rel dh 0 dS_f 0 db 6.66e-16 dQs(vs normal-flow solver faces) 4.44e-16
    sand wall   b=50.00 h=1.2157: max rel dh 0 dS_f 0 db 0 dQs(vs normal-flow solver faces) 0
    gravel self b=102.50 h=0.5949: max rel dh 0 dS_f 3.33e-16 db 2.22e-16 dQs(vs normal-flow solver faces) 4.44e-16
    gravel wall b=40.00 h=1.0632: max rel dh 0 dS_f 3.33e-16 db 0 dQs(vs normal-flow solver faces) 8.88e-16

(c) Jacobian of `_coupled_system` against central differences (12 nodes, perturbed bed and depths, `a = 1.5`), each
row scaled by its largest entry:

    sand: h range 0.292-4.400 m, h_max 7.014, nodes beyond 0
      largest row-scaled |J - J_fd|: 8.4e-08 at (17, 18)
    gravel, pool beyond the floor depth: h range 0.537-7.580 m, h_max 4.902, nodes beyond 1
      largest row-scaled |J - J_fd|: 1.1e-07 at (19, 20)

Dead end (pre-existing, not of this branch): sand at S = 0.02 with the outlet raised 0.5 m does not converge on the
depth either (`BackwaterWarning`, energy-head residual 0.00699792 m on the depth, 0.00699806 m on the hydraulic
radius): an odd-even depth pattern near Froude 0.89 (scratchpad `dbg_a.py`). Checks use S = 0.005 and 0.002.

## Tests (tests/test_backwater_hydraulic_radius.py, commit 133c5f3)

Stated before each was written: (1) the quantity the code touches, (2) the quantity the test reads, (3) same object?

- `test_the_section_at_a_depth_inverts_the_normal_flow_channel` (gravel, sand): (1) `self_formed_at_depth(Q, h)`;
  (2) its `(S, b)` at the normal-flow channel's depth, against that channel's `S` and `channel_width`; (3) yes, an
  identity (the one inverts the other), rtol 1e-13; plus the floor channel's width and continuity at `h_max`.
- `test_a_wide_shallow_backwater_approaches_the_one_on_the_depth`: (1) the section relation on the hydraulic radius;
  (2) the solved depth profile against the one on the depth, at Q and 4Q; (3) not the same object (the depth follows
  from the section through the energy equation), so the test reads the scaling, not a value: the difference must
  fall by 4 as `h / b` does (measured 8.571e-4 / 2.1425e-4 = 4.0005; rel 2e-2 asserted).
- `test_normal_outlet_on_a_uniform_reach_is_normal_flow_on_the_hydraulic_radius` (sand S = 0.002, gravel S =
  0.005, self-formed): (1) the section; (2) depth, friction slope, width and capacity of the profile solved from a
  start 30 % too deep, against the closure's normal-flow channel and `width_and_flux_in_valley`; (3) yes at normal
  depth (the section at the normal depth is the normal-flow channel), rtol 1e-9.
- `test_jacobian_of_the_coupled_system_matches_central_differences` (sand; gravel with a node deeper than
  `1.1 h_max`): (1) `step_equations` through the new section; (2) the assembled Jacobian against central differences
  of `_coupled_system`'s residual; (3) yes. Row-scaled tolerance 1e-5 (the rock test's).
- `test_a_raised_outlet_conserves_sediment_on_the_hydraulic_radius`: (1) the process path
  `GravelBed(backwater=True, hydraulic_radius=True)`; (2) stored sediment against supply less outflow over one
  backward-Euler step (`tol = 1e-9`, warnings as errors), with the pool deeper than `h_max`; (3) the balance is a
  property of the finite-volume scheme, not of the section: the test guards that the path runs and converges.

Shown to bite (each break applied with a scratchpad string swap, the suite run, the swap reversed, and `git status`
/ `git diff --stat` empty afterwards; `git checkout --` is blocked by a hook here):

| break | failed |
|---|---|
| B1 width `4 R / eps` in place of `2 R / eps` | section (2/2), wide-shallow, normal outlet (2/2): 5 failed, 3 passed |
| B2 slope `c1 / h` (the depth's) in place of `c1 / R` | section (2/2), normal outlet (2/2): 4 failed, 4 passed |
| B3 scalar Newton cut to 2 iterations | section (2/2): 2 failed, 6 passed |
| B4 refusal restored in `DiffusionProcess` | conservation: 1 failed, 7 passed |
| B5 root tolerance 1e-15 -> 1e-2 | section (2/2), normal outlet (sand): 3 failed, 5 passed |
| B6 `dQs_dh` times 1.1 in `step_equations` | Jacobian (2/2): 2 failed, 6 passed |

B2 does not trip the wide-shallow test, as it should not: a slope off by `O(h / b)` still converges to the depth in
proportion to `h / b`. The Jacobian test does not trip on B1-B5: the section enters the Jacobian only through
forward differences of itself, so a wrong but smooth section is still differentiated consistently; it guards the
assembly the section runs through (B6).

Tests changed: `test_compound_backwater.py` and `test_alluvial_process.py` asserted the refusal; they now assert
that `hydraulic_radius=True` with backwater and no floodplain builds a `GraduallyVariedFlow` on the hydraulic radius,
and that the default under backwater is still the depth.

## Other combinations the lifted refusal opens

Rock under the alluvium with backwater on the hydraulic radius now runs too (it takes the same
`GraduallyVariedFlow`). Smoke run only, not a test (sand, 300 m3/s, 400-m valley, 30 nodes at 1 km, rock 1 m down,
water level 8 m, 5 steps of 1 yr): all four of rock/no rock by depth/hydraulic radius ran, and all four raise the
same `RuntimeWarning: invalid value encountered in power` (so it is pre-existing on `main`, not of this branch;
not chased). Junctions with the new section are not tested separately: the section is per node, and a junction
changes only which node is downstream.

## Default tier

`OMP_NUM_THREADS=1 PYTHONPATH=src /home/awickert/anaconda3/bin/python tests/run_tests.py -j 4` at 7d00733 (the runner
took 2 workers), last line:

    every file (tier default): 1225 passed, 0 failed, 1 skipped or expected to fail, in 250 s (90 files, 95 jobs, 2 workers)

Before the change, the backwater and hydraulic-radius files (test_backwater, test_compound_backwater,
test_rock_backwater, test_scaled_hydraulics, test_closures, test_alluvial_process, test_debord, test_one_wall_cap,
test_critical_control) gave 111 passed, 0 failed (`run_tests.py -j 4`, at b1d4be3).
