STATUS: COMPLETE

# The analytical (scaled) form of the evolving channel's hydraulics: working notes

Branch `feature/scaled-depth` (worktree `~/models/FluvTree-scaled-depth`), from 0e67364.
Brief (AW, relayed 2026-12-05): "build the analytical form as an option. This is always
good to have, at very least for testing."

## What now exists

`EvolvingChannelSolver(..., hydraulics_form="plain" | "scaled")` (default "plain",
validated, in the class docstring; `fluvtree.EvolvingChannel` passes it through as a
solver option). In `src/fluvtree/solvers/evolving_channel.py`:

- `_hydraulics_plain` (the section's hydraulic block of `_section`, moved verbatim,
  3ab0414) and `_hydraulics_scaled` (new) return the same keys; `_section` calls one or
  the other (one dispatch) and the transport, width law, exchange, Rouse layer and
  floor that follow are shared, so `_system` and its sediment balances are untouched.
- `_reference_depth` (h_ref), `_conveyance_scaled` (the shape ratios), `_face_depth_scaled`,
  `_critical_depth` (both forms); dispatches at the top of `_floor_raw` and `_face_depth`;
  the scaled section carries `lam = h / S`, which `_fitted_weight`, `_fitted_outlet` and
  `_junction_below` take where it is present; `solve_flow` takes the scaled velocity.
- Newton's iteration is Stage 1's, unchanged (eta_N = h / h_ref,N, h_ref,N of
  `_depth_scale`); nothing new is stored on the solver; the state is `h` on the network.

## The mathematics

Notation: channel width b, valley width B, W = B - b, bank height Hp = max(H, 0), depth
h, depth over the floodplain y = max(h - Hp, 0), resistance K (channel), K_fp
(floodplain), Manning's form u = K S^(1/2) R^(2/3).

**Reference.** h_ref is the normal depth of a wide channel of width w_ref at the slope
S_ref, Q = K w_ref S_ref^(1/2) h_ref^(5/3). With a = w_ref / b and sigma = S_ref a^2,
Q / (K b) = sigma^(1/2) h_ref^(5/3), and eta = h / h_ref.

**Shape of the section, over that of its channel taken wide** (no discharge in any):

    rc  = R_c / h = b / (b + 2 min(h, Hp))          (1 with depth for radius)
    y/h = (h - Hp) / h where y > 0, else 0
    rf  = R_f / h = (y/h) W / (W + 2 y)             ((y/h) with depth for radius)
    a_f = A_f / (b h) = (W / b)(y/h)
    k_c = K_c / (K b h^(5/3)) = rc^(2/3)
    k_f = K_f / (K b h^(5/3)) = (K_fp / K) a_f rf^(2/3)
    kappa = k_c + k_f = K_t / (K b h^(5/3)),   A / (b h) = 1 + a_f .

Debord's drag multiplies K_c by A(r), r = R_f / R_c = rf / rc, and K_f by
(1 + (A_c / A_f)(1 - A^2))^(1/2), A_c / A_f = 1 / a_f: a function of these ratios alone,
so it is applied to k_c, k_f as they stand (`debord_conveyances` called with them). As
h -> 0 below the banks: rc -> 1, y/h, rf, a_f, k_f -> 0, k_c -> 1, kappa -> 1; at h = 0
the same values come out of the formulas (y > 0 is the floodplain's own mask).

**Friction slope.** S = (Q / K_t)^2 = (sigma^(1/2) h_ref^(5/3) / (h^(5/3) kappa))^2:

    S = sigma eta^(-10/3) / kappa^2 .

The owner's form S_ref a^2 eta^(-10/3) phi, with phi = 1 / kappa^2 -> 1 as the depth falls.

**Velocity.** u = Q / A = K b sigma^(1/2) h_ref^(5/3) / (b h (1 + a_f)):

    u = u_ref / (eta (1 + a_f)),   u_ref = sigma^(1/2) K h_ref^(2/3) .

**Velocity head and specific energy.** With the divided section's coefficient
alpha = (K_c^3 / A_c^2 + K_f^3 / A_f^2) / (K_t^3 / A^2) = (k_c^3 + k_f^3 / a_f^2)(1 + a_f)^2 / kappa^3:

    alpha u^2 / (2 g) = h_ref Fr_ref^2 c_E / (2 eta^2),
    Fr_ref^2 = u_ref^2 / (g h_ref) = sigma K^2 h_ref^(1/3) / g,   c_E = (k_c^3 + k_f^3 / a_f^2) / kappa^3 ,
    E = h + h_ref Fr_ref^2 c_E / (2 eta^2)  ( = h_ref [eta + Fr_ref^2 c_E / (2 eta^2)] ) .

E is written with h for its first term (h = h_ref eta where there is discharge), so that
at h_ref = 0 it is E = h at any depth, the plain form's limit (a pond; the floor's
table and the section below a dry tributary under junction "level" probe such depths).

**Channel and floodplain slopes of the boundary stress (Debord).** S_c = S (k_c / rc^(2/3))^2,
S_p = S (k_f / k_f0)^2 where y > 0 (k_f0 before the drag), else S.

**Hydraulic radius and Shields stress.** R_c = h rc, R_f = h rf; tau* = R_c S_c / (R D)
= rc h_ref sigma eta^(-7/3) (k_c/rc^(2/3))^2 / (kappa^2 R D) -> 0 as h_ref -> 0. The
transport is the closure's law of (R, S) as before.

**Floodplain's share of the conveyance.** phi = K_f / K_t = k_f / kappa.

**Fitted weight.** lam = h / S = h_ref eta^(13/3) kappa^2 / sigma: finite, and 0 at
h_ref = 0 (the limit along the flow that the zero-discharge work chose, psi = 1).

**Depth at a face.** K_t = Q / S^(1/2) becomes eta^(5/3) kappa(h_ref eta) = (sigma / S)^(1/2):
Newton's method in x = ln eta (the plain one is in ln h, x shifted by ln h_ref), h = h_ref eta.

**Critical depth** (start value where water returns): h_c = ((Q / b)^2 / g)^(1/3) =
h_ref (sigma K^2 h_ref^(1/3) / g)^(1/3) = h_ref Fr_ref^(2/3). It tends to zero as
h_ref^(10/9): eta_c = Fr_ref^(2/3) ~ h_ref^(1/9).

**Energy row** (standard step, node i to node d below, weight psi):
z_t,i + E_i - z_t,d - E_d - L [psi S_i + (1 - psi) S_d] = 0 with E and S above. As h_ref
-> 0 at a fixed eta, E -> 0 and S -> sigma eta^(-10/3): the row becomes
z_t,i - (z_t,d + E_d) = L [psi sigma_i eta_i^(-10/3) + (1 - psi) S_d], normal flow, with a
root eta_i = (psi L sigma_i / D_i)^(3/10) where D_i = z_t,i - (z_t,d + E_d) - (1 - psi) L S_d
> 0, and NONE where D_i <= 0 (a pool: the energy level below stands above the bed). See
"Zero discharge" below for what is built.

## Design choices (each a PROPOSAL for AW)

1. Name `hydraulics_form`, values "plain" (default) and "scaled".
2. Inside the section the reference is S_ref = 1 and w_ref = b, so sigma = 1 and
   h_ref = (Q / (K b))^(3/5): the normal depth of a wide channel of the section's own
   width at a friction slope of one. Any pair cancels out where Q > 0; this one needs
   nothing but the section's own arguments. Stage 1's h_ref (the floodplain's slope,
   the width at the start of the solve, a power of two) needs the state on the network:
   reading it costs 21 us per call against 42 us for the width law's whole section
   (timeit, 60 nodes), on about 25,000 section calls a step. So the section's eta and
   Newton's eta_N differ by a factor fixed for each node and call, (S_ref,N)^(3/10)
   (b_ref,N / b)^(3/5) times the rounding to a power of two.
3. At no discharge (h_ref = 0) eta is taken as 1 and sigma as 0: the pond's limits,
   which are the plain form's (S = 0, u = 0, head = 0, E = h). This is the one place the
   scaled hydraulics test for no discharge (`on = h_ref > 0`), and it stands in for the
   plain form's seven `_flowing` limits of the hydraulic block.
4. The energy row of a node with no discharge stays h = 0 in both forms (below).
5. A floodplain with relief (the trial `_floodplain_relief`, off) is not written in the
   scaled form: `_hydraulics_scaled` hands it to the plain form.
6. E written as h + head (not h_ref eta + head): the same where Q > 0, the pond's E = h
   where Q = 0.

## Zero discharge: the sites that came out, the sites that stayed

Removed from the scaled path (the plain path keeps them):
- `_section` (via `_hydraulics_plain`): `Kt_d`, `A_d` (friction slope, velocity), the
  friction slope `_flowing(dry, (Q / Kt_d)**2, 0)`, the velocity, Debord's channel slope,
  the velocity head, and `phi = K_f / Kt_d`: each finite as it stands at h_ref = 0.
- `_floor_raw`: its velocity head and friction slope.
- `_fitted_weight`: `S = where(dry, 1, S)`, `lam = where(dry, 0, h / S)` (lam from the
  section; `_fitted_pair` guards S at a reach whose upper node is dry, as before).
- `_fitted_outlet`: lam of the outlet node; `_junction_below`: lam of the section below
  a dry tributary.

Kept in both forms, and why:
- Scaled hydraulics, `on = h_ref > 0`: eta = h / h_ref is 0 / 0 at Q = 0, h = 0. Its
  limit depends on the path (normal flow: eta finite; a pond: eta -> infinity).
- `_section`: the transport law at R = 0 (`R_q`, and `q_bed`, the narrowing term): the
  law belongs to the closure, and Engelund and Hansen's divides by R (C_f = g n^2 /
  R^(1/3)); with S = 0 and R = 1 written in, every closure here gives 0.
- `_section`: the exchange X = Xi Qc (h - Hp) / (b h) = Xi (Qc / b)(1 - Hp / (h_ref eta))
  and its rate Xi Qc / (b h_ref eta): Hp / h_ref -> infinity times Qc -> 0. The limit is
  0 for the closures here (below the threshold q = 0; Engelund and Hansen's q / h ~
  h_ref^(11/6)), but at Q = 0 exactly it is 0 / 0 and the product belongs to the closure.
- `_section`: the Rouse layer, already finite (Hp / max(h, Hp)); its limit as h_ref -> 0
  is no load above the banks.
- `_fitted_pair` `dry_u`: a reach whose two nodes are both dry has lam_u = lam_d = 0 and
  rho = 0 / 0 (rho is homogeneous of degree one in the two lams, -> 0, psi -> 1, along
  the flow; at 0 exactly the form has no value).
- `_faces` "law", `on`: below a dry cell, the law's difference quotient in S at S = 0.
- `_section_with_partials`, `_energy_rows`: the difference step of 1e-7 m at depth zero.
- `_floor_table`: the grid of a dry node on 1 m (h_c = 0 there).
- `_system`, `_energy_rows`: the energy row of a dry node is h = 0; `_newton`,
  `_flow_only`: h >= 0 allowed there.

Why the energy row stays h = 0 (`pool_example.py`, `pool_example_output.txt`): along
normal flow (eta fixed as h_ref -> 0) the row has a root only where D_i > 0. Example 1,
three nodes (L 1,000 m, S_ref 1e-3, the node below at E_d 0.5 m, S_d 1e-3):

    Example 1: L 1000 m, S_ref 1e-3, node below at E_d = 0.5 m, S_d 1e-3
      bed of i above d [m]   psi   D [m]      eta root
           1.5               0.5   +0.500     1.0000
           1.5               1.0   +1.000     1.0000
           0.3               0.5   -0.700     pool (no root)
           0.3               1.0   -0.200     pool (no root)
          -0.2               0.5   -1.200     pool (no root)
          -0.2               1.0   -0.700     pool (no root)

A dry tributary whose last bed stands below the trunk's energy level (common on short
cells: a drop of S L under a trunk deeper than that), or a scour hole in a dry reach, is
such a pool; there the depth of a small discharge is the pond's, eta -> infinity. In the
switched-off network of `small_discharge_check.py` (1-km cells, slope 0.005) every dry
node has a root (example 2: D(1/2) from +1.30 m at the last node to +5.0 m, eta 0.81 to
1.22; with psi = 1, eta 1.000 to 1.056), but a row that has a root on one bed and none on
another, or that loses it when the trunk rises in the solve, is not one equation. Under
the scaled form the dry node's depth is zero at any eta (h_ref = 0), and with sigma = 0
its eta changes nothing; so the row h = 0 is kept, as the limit. Example 2 also shows the
depth at f = 1e-6 alternating 1.32e-4 / 1.80e-4 m from node to node about the normal
depth 1.48e-4 m (psi = 1/2 on cells 3e4 backwater lengths long; plain form; noted, not
followed).

## Checks (commands in each script's docstring; outputs beside it)

### 1. Default unchanged

- Whole suite with `suite_dump_plugin.py` on a clean export of 0e67364 (scratchpad)
  and on the worktree with both forms built (the scaled not used by any test then):
  `compare_suite_dumps.py`: 1570 of 1588 records equal to the bit; the 18 others in two
  tests (`test_mixed_regime_flow.py::test_the_face_follows_the_fitted_weight`, up to
  7.1e-10 m of width; `test_junction_level.py::test_the_rule_is_an_argument_of_the_process_and_is_checked`,
  1.1e-15). Rerun alone, both files in each tree: 37 of 37 equal to the bit; and the
  baseline suite's own records of the first test differ from the same test rerun alone
  in the baseline (0 of 16 equal), so the difference is run to run in the suite, not
  the change.
- Mobile-bed runs and golden subset: see "agreement" (plain against plain stored) below;
  full suite after the refactor alone (3ab0414): 609 passed, 0 failed.
- Full suite with everything: `all: 624 passed, 0 failed ... in 167 s` (609 + 15 new).

### 2. The two forms agree where Q > 0 (`agreement_check.py`, outputs `agreement_check_<group>_output.txt`)

Same start, flow alone with the suite's settings (floor 0.1, fit 10/3, outlet fit):

    fixed: largest relative depth difference 2.070e-11        (36 cases x 1,000/100/10 m; 108 solves)
    floodpl: largest relative depth difference 1.063e-11      (7 F_ cases x rough, debord x 3 spacings)
    Y: largest relative depth difference 3.216e-11            (7 regime sets x 100/10 m x energy/level)

All converged in both forms; Newton iterations summed 306/306, 121/121, 115/115, no
solve with a different count. Mobile-bed runs (built with the option; largest
|scaled - plain| / max|plain|):

    gravel  it   53/  53  parts  20/ 20  sec    0.9/   1.1  depth 1.83e-11  thalweg 1.99e-13  floodplain 2.00e-13  width 1.58e-11
    sand    it  131/ 131  parts  22/ 22  sec    8.6/   9.8  depth 1.74e-13  thalweg 2.38e-14  floodplain 6.86e-15  width 1.42e-13
    Y       it   45/  45  parts  13/ 13  sec    2.8/   3.1  depth 4.07e-13  thalweg 5.65e-14  floodplain 9.17e-15  width 6.94e-13

(seconds there with other runs on the machine; timing below).

### 3. Jacobians (`jacobian_check.py`, `jacobian_check_output.txt`)

junction "level"; largest |J - central difference| / max|J|, plain / scaled:

    state      width  floor  fit    system (plain / scaled)   energy (plain / scaled)
    in bank    law    -      -      2.31e-06 / 2.31e-06       3.14e-06 / 3.14e-06
    in bank    law    -      10/3   5.81e-07 / 5.79e-07       5.33e-06 / 5.33e-06
    in bank    law    0.1    -      2.31e-06 / 2.31e-06       3.14e-06 / 3.14e-06
    in bank    law    0.1    10/3   5.81e-07 / 5.79e-07       5.33e-06 / 5.33e-06
    in bank    held   -      -      3.14e-06 / 3.14e-06       3.14e-06 / 3.14e-06
    in bank    held   -      10/3   5.33e-06 / 5.33e-06       5.33e-06 / 5.33e-06
    in bank    held   0.1    -      3.14e-06 / 3.14e-06       3.14e-06 / 3.14e-06
    in bank    held   0.1    10/3   5.33e-06 / 5.33e-06       5.33e-06 / 5.33e-06
    over bank  law    -      -      6.22e-07 / 6.20e-07       5.96e-06 / 5.96e-06
    over bank  law    -      10/3   3.17e-07 / 3.15e-07       5.21e-06 / 5.20e-06
    over bank  law    0.1    -      6.22e-07 / 6.20e-07       5.96e-06 / 5.96e-06
    over bank  law    0.1    10/3   3.17e-07 / 3.15e-07       5.21e-06 / 5.20e-06
    over bank  held   -      -      5.96e-06 / 5.96e-06       5.96e-06 / 5.96e-06
    over bank  held   -      10/3   5.21e-06 / 5.20e-06       5.21e-06 / 5.20e-06
    over bank  held   0.1    -      5.96e-06 / 5.96e-06       5.96e-06 / 5.96e-06
    over bank  held   0.1    10/3   5.21e-06 / 5.20e-06       5.21e-06 / 5.20e-06
    largest miss of the scaled form: 5.96e-06

The misses are those of the forward differences inside (1e-7 of the depth), the same in
both forms. The floor does not act at this state (the same numbers with and without).

### 4 and 5. Small and zero discharge, both forms (`small_discharge_check.py`, outputs `small_discharge_check_<form>_output.txt`)

Run under errstate(all="call", under="ignore"), every event logged. First step at f
(step 2) and the last (step 5); the two forms print the same in every column but seconds:

    f       ok(2)  it  parts(2)  min h step 2 [m]  min eta_N   parts 3,4,5   bed vs f=0: thalweg / floodplain / width [m]
    1       True    2    1       5.89153e-01      1.1783      1, 1, 1       1.2460e+01 / 1.3275e+01 / 3.9164e+02
    1e-3    True    4   18       8.31148e-03      1.0639      2, 2, 1       3.2150e-01 / 1.8614e-04 / 9.0161e-04
    1e-6    False   4   30       1.31580e-04      1.0779      2, 2, 1       4.5356e-03 / 6.7622e-03 / 3.4012e-02
    1e-9    False   4   31       2.08536e-06      1.0933      2, 2, 1       4.5357e-03 / 6.7623e-03 / 3.4012e-02
    1e-12   False   4   33       3.30507e-08      1.1090      2, 2, 1       4.5365e-03 / 6.7632e-03 / 3.4013e-02
    0       True    4   18       0                0           2, 2, 1       0

("ok" False: the step's last part accepted under-converged, the "Newton did not
converge" warning; the plain form's 1e-6 bed against f = 0 is 4.5355e-03.) Events: none
in either form at f = 1, 1e-3, 1e-6; overflow in `exp` in `_width_relaxation`
(`b_eq - gap * np.exp(-arg)`, computed for every cell before `np.where` keeps those with
arg > 0) at plain f = 0 (14) and scaled f = 1e-9 and 1e-12 (30 at 1e-12): the rejected
cells of a shared routine, not the hydraulics; the state finite in every run. Under
errstate "raise" (a first run) these overflows end the step, in both forms.

5. The stall: parts of the first step 30, 31, 33 at f = 1e-6, 1e-9, 1e-12 in BOTH forms
(Stage 1 measured 30 and 31): the analytical form does not change it, as predicted
(S ~ eta^(-10/3) is as steep in the scaled variable).

The bed differences against f = 0 at f <= 1e-6 (4.5 mm) are the time-step error of a
first step taken in other parts (as found before, docs/analysis-discharge-each-step).

### 6. Timing

Full suite, default form: 219 s on the baseline export against 214 s on the worktree
(the dump runs, `real 3m46.955s` against `3m42.561s`, the machine shared); with the new
tests 167 s. `timing_check.py` (`timing_check_output.txt`, best of five, load ~2.4):

    plain   section   174.1 us   only_width   26.8 us   step 0.0246 s
    scaled  section   190.4 us   only_width   35.6 us   step 0.0322 s
    plain   mobile gravel 0.68 s   sand 6.28 s   Y 2.04 s
    scaled  mobile gravel 0.82 s   sand 7.64 s   Y 2.46 s

The scaled form costs about a fifth more (the width law's section 33 % more: the shape
ratios and the powers of eta), with the same iterations and parts.

### 7. Tests (`tests/test_scaled_hydraulics.py`, subset "dynamic")

15 tests: the option validated and passed through; every quantity of the section the
same in both forms (S, S_channel, S_floodplain, E, phi, Qc, Qf, X, relax, Rc, Rf, y; in
and over bank; Q 1e3 to 1e-9; four floodplain forms; depth or hydraulic radius) to
1e-12; floor, face depth, critical depth; the scaled section at Q = 0 finite as it
stands without `dry` (S, S_c, S_p, u, head, lam = 0, E = h) under errstate raise; the
energy row at Q = 0 is h = 0 with an identity row in both forms and the step's beds
agree; the Jacobian of `_system` and `_energy_rows` with junction "level", floor and
fitted weight; a mobile-bed run the same in both forms to 1e-9.

Bite: against the source of 0e67364 (the file copied into a clean export): 15 of 15
fail (`bite_without_output.txt`). With a deliberate error in one scaled term
(`bite_plugin.py`, `bite_terms_output.txt`):

    S_power   (S eta^(-1e-6))           11 failed, 4 passed: the eight section identities, floor/face, dry step, mobile run
    head      (velocity head x 1+1e-6)  10 failed, 5 passed: the eight section identities, floor/face, dry step
    lam_power (lam x eta^0.5)            2 failed: the two Jacobian tests (system, energy)
    dry_S     (sigma 1 at Q = 0)         1 failed: the zero-discharge section test

Each scaled term is read by at least one test; the error in h / S is seen only by the
Jacobian (the residual reads psi, whose value moves little), and the dry friction slope
only by the section test (it changes no bed).

## Proposals (one line each)

- The option's name `hydraulics_form` and values "plain" / "scaled".
- The section's reference S_ref = 1, w_ref = b (h_ref = (Q / (K b))^(3/5)), not Stage 1's.
- At Q = 0: eta = 1, sigma = 0 (the pond's limits, the plain form's values).
- E written h + head so that E = h at Q = 0.
- The energy row of a dry node kept h = 0 in the scaled form.
- Relief of the floodplain left to the plain form inside the scaled path.
- The tests' tolerances: 1e-12 (section), 1e-13 to 1e-14 (floor, face, critical
  depth), 2e-5 (Jacobian), 1e-9 (mobile run, 1e-10 the dry step).

## Not done

- The normal-flow row for a dry node (eta solved at Q = 0) is not built: no root in a
  pool, and the Jacobian of `_system` is in h (a column at h_ref = 0 would need its
  derivatives in eta throughout `_system`, `_faces`, `_junction_rows`, `_energy_rows`).
- The overflow in `_width_relaxation`'s exp is reported, not changed.
- Newton's h_ref (Stage 1) and the section's are not one; see proposal 2.
