STATUS: COMPLETE (round 2: fold built, NaN raises, scaled-depth reference regenerated under option A; suite 1041 passed)

# Diffusion-side decisions: notes

Worktree ~/models/FluvTree-diffusion-tidy, branch feature/diffusion-decisions, from feature/dynamic-width 369fc2b.
Four decided items (AW): (1) fold the two valley-wall caps into one; (2) BDF2 restart on a step ratio above
1 + sqrt(2); (3) the per-node step weights as a read-only property; (4) gravel in the width modes, tested.
Kept as decided: `_assemble_faces_loop` stays private as the bit-identity reference; `evolve(iteration="auto")`
stays the default.

## Log

### Item 1 (fold the two caps): STOPPED at a disagreement, as a question for AW (2026-12-08)

The two implementations, as they stand at 369fc2b:
- DiffusionSolver `width_mode="capped"` (`TransportClosure.sediment_discharge_capped`): Q_s = whichever of the
  self-formed flux `sediment_discharge(Q, S)` and the wall-bound flux `sediment_discharge_fixed_width(Q, S, B)` is
  larger in magnitude. Its docstring states the condition under which that is the cap: a fixed-width flux that falls
  with width and equals the self-formed flux at the self-formed width.
- FiniteVolumeSolver (`valley_confined=True`, `_width_and_flux`): b = min(channel_width(Q, S), B) by
  `fluvtree.width.select_channel_width`, then Q_s = `sediment_discharge_fixed_width(Q, S, b)`.

Same in both (checked, `solver_faces.py`): the faces (identical up/down arrays), the slopes and the valley widths on
every face (`np.array_equal`: the valley width at the bed elevation from the storage geometry, averaged over the
face's two nodes, in both), the flux law at the wall, and the head supply at S0 (to 1e-15 relative).

Where they differ: `compare_rules.py` (closures alone; Q 10, 1000, 20000 m3/s x S 1e-5 to 6e-2 x B / b_thr from
1e-16 to 1e3) and `solver_faces.py` (both solvers on one confluence network whose valley narrows to 1 % of its
upstream width):

    compare_rules.py, same regime: max rel diff  sand 2.067e-15, sand R_h 1.417e-15, gravel WP 3.244e-15,
      gravel WP R_h 8.323e-16, WP tapered 3.266e-15, Parker 1990 4.240e-15, Wilcock-Crowe 2.422e-15
    regimes differ (B / b_thr range):
      sand (no R_h): nowhere;   Wilcock-Crowe: nowhere
      gravel WP and WP tapered: B / b_thr <= 2.09e-12;   Parker 1990: <= 1.38e-16
      sand R_h: up to 0.631 (Q 10, S 2e-4), 0.0186 (Q 10, S 1e-5), ...
      gravel WP R_h: up to 0.871 (Q 10, S 3e-3), 0.0141 (Q 1000, S 3e-3), ...
    solver_faces.py (77 live faces, 35-36 wall-bound):
      sand        max rel flux diff 1.715e-15, faces differing by > 1e-12: 0
      sand R_h    max rel flux diff 8.368e-01, 4 faces; worst Q 4500 S 1.449e-4 B 31.88 m (b_thr 864.6 m):
                  diffusion 2.0781e-01, finite volume 1.1314e-01 m3/s
      gravel      max rel flux diff 3.050e-15, faces differing by > 1e-12: 0
      gravel R_h  max rel flux diff 3.576e+01, 9 faces; worst Q 450 S 1.945e-3 B 3.188 m (b_thr 152 m):
                  diffusion 1.2421e-02, finite volume 3.3789e-04 m3/s

Mechanism (`rh_example.py`, measured): with the hydraulic radius, the wall-bound flux is not monotone in width.
In a valley much narrower than the self-formed channel the flow is deep and R_h tends to B/2, so Q_s at B falls
below the self-formed flux (sand R_h, Q 10, S 2e-4, b_thr 14.69 m: at B = 0.63 b_thr = 9.25 m, wall-bound
1.4144e-04 against self-formed 1.4162e-04 m3/s; at B = 0.3 b_thr, 7.0181e-05). The max rule then takes the
self-formed flux, i.e. a channel 14.7 m wide in a 9.25-m valley; the min rule keeps b = B. Without R_h the same
non-monotonicity exists for gravel (Q_s ~ b^0.1 far above threshold), but only below B / b_thr ~ 2e-12.
A second, round-off-sized difference: in the self-formed regime the diffusion side evaluates the power law
k_Qs I Q S^p, the finite-volume side the fixed-width law at b_thr; algebraically equal, 2e-15 to 4e-15 apart.

Not folded (the stop rule of the task). Question for AW: with the hydraulic radius on, a channel in a valley much
narrower than its self-formed width carries less at the wall than it would self-formed. Should the cap be the
width rule (b = min(b_thr, B), flux at that width: the finite-volume solver, and "the widest the channel can be"),
or the flux rule (the larger flux: the diffusion solver's capped mode)? My reading is that the width rule is what
"the widest the channel can be" says and that the flux rule is an implementation that equals it only where the
fixed-width flux falls with width; I have not chosen. If the width rule: the fold is one closure method
(width from `select_channel_width`, flux from `sediment_discharge_fixed_width` at it), FiniteVolumeSolver bit-identical,
diffusion capped changed by round-off without R_h (2e-15 relative per face) and by the table above with R_h.

### Item 2 (BDF2 restart on a step ratio above 1 + sqrt(2)): built

Source, read: Soderlind, Fekete and Farago (2018), "On the zero-stability of multistep methods on smooth nonuniform
grids", arXiv:1804.04553, Sect. 4, eqs. (4.1)-(4.4): for variable-step BDF2 on y' = 0 the extraneous recursion is
stable when r^2 / (1 + 2 r) <= 1, "which holds for 0 < r_n <= 1 + sqrt 2", "the same as the classical bound found in
[9, p. 405-406]" (Hairer, Norsett and Wanner 1993; not read by me). r^2 / (1 + 2 r) is c / a of the solver's own
weights (`_bdf2_weights`), the multiplier of the history term.

Misbehavior without the restart (`ratio_jump.py`, at 369fc2b): sand reach, Q 1000 m3/s, no supply, start at 4e-4
(twice the head slope), base level 0 m; five steps of 20 yr, then one step w times longer. Lowest bed after it:

    w     no width mode: as is / history dropped / 400 Euler steps    capped: as is / dropped / reference
    2.0   +2.1098e-01 / +2.1655e-01 / +2.1005e-01                     +2.1466e-01 / +2.2001e-01 / +2.1366e-01
    2.5   +1.9604e-01 / +2.0454e-01 / +1.9525e-01                     +1.9979e-01 / +2.0799e-01 / +1.9890e-01
    5.0   +1.3194e-01 / +1.5853e-01 / +1.3375e-01                     +1.3580e-01 / +1.6180e-01 / +1.3734e-01
    20.0  -1.2507e+00 / +6.1170e-02 / +6.8827e-03                     -3.6633e+00 / +6.2958e-02 / +7.6750e-03
    100.0 -6.4744e+00 / +1.1355e-02 / nan                             -5.4060e+01 / +1.1743e-02 / -3.7804e-09

(The nan of the default-mode reference at w = 100, 400 Euler steps of 5 yr, is a breakdown of those fine steps on a
bed near zero slope, not examined here; it is the reference, not the solver under test.)

Built: `MAX_BDF2_STEP_RATIO = 1 + sqrt(2)` in `solvers/diffusion.py`; in `evolve`, before each step, a ratio
dt / dt_prev above it drops the history (as `_restart_where_changed` does), so the step is the self-starting
backward-Euler step and BDF2 resumes after it. After the change, `ratio_jump.py` "as is" equals "history dropped"
(w 20: +6.1170e-02; w 100: +1.1355e-02).

Test `tests/test_bdf2_step_ratio.py` (reads the bed against base level after a 20x step, and the step's time weight
a at ratios 2.4 and 2.5). Bite, the solver change stashed: 3 failed, 1 passed
(bed -1.2507237652440406 m no width mode, -3.663283586195483 m capped; ratio 2.5 weight not 1; ratio 2.4 passes, as
it should); with the change: 4 passed.

Defaults: `step_hash.py` (10 runs: sand/gravel no width mode, capped, valley, capped on a reached tapered floor;
uniform steps and steps doubling and halving) and `../analysis-valley-merge/width_hash.py` (12 runs), at 369fc2b
(`step_hash_369fc2b.txt`, `width_hash_369fc2b.txt`) and after: identical, all 22 (`diff` empty).
Not changed: FiniteVolumeSolver, whose step control already limits growth to 10 % a step (with step_control=False
it has no such guard; not in this item).

### Item 3 (per-node step weights, read-only): built

Name: `DiffusionSolver.step_weights` (proposal, one sentence: the plain name of the thing, as `_step_weights` had it,
public and read-only). A property returning copies of the `(a, b, c)` arrays of the last step (flat node order),
`None` before the first step; assignment raises. Documented in its docstring, in `evolve` (the conserved form), and
CHANGELOG (Added).

Run budget (`step_weights_budget.py`, the run of `tests/test_step_weights.py`: sand, capped, tapered floor H = 1 m
3 m under the upper half, supply 0.1 Q_s,eq, steps of 1, 1, 2, 1, 3, 1, 1 x 1e11 s):

    step 1 DT: Euler nodes 101 of 101 (self-start); step 1 DT: 8 of 101; step 2 DT: 21; step 1 DT: 11;
    step 3 DT: 101 of 101 (ratio 3, the item-2 restart); steps 1 DT: 0 (a 1.25, then 1.5)
    throughput 5.772491e+10 m3, gap V^N-V^0 - sum dt F 2.313630e+10 m3 (4.008e-01 of throughput),
    correction from the weights 2.313630e+10, gap - correction 7.133e-03 m3 (1.236e-13 of throughput)

Bites (each a mutation of a copy, run, file restored and checked with `cmp`):
- property removed: 2 failed (AttributeError).
- Euler nodes reported with BDF2's c (`c=np.where(euler, wc, wc)`): budget test fails (gap - correction
  5.2155e10 m3 against a tolerance of 57.7 m3); read-only test passes.
- all per-node Euler weights dropped: fails at the test's own check that the run mixed Euler and BDF2 nodes.
Defaults: `step_hash.py` identical to 369fc2b (the property reads; it computes nothing new).

### Item 4 (gravel in the width modes): tested; one failure found and kept visible (question)

Verified: `GravelClosure` has a fixed-width law (`sediment_discharge_fixed_width`, Wickert and Schildgen 2019,
Sect. 2.2, Wong-Parker on the bed stress of flow Q in width b; equal to the self-formed flux at b_thr), so the
DiffusionSolver accepts it in both width modes.

`gravel_modes.py` (20-km reach, 41 nodes, Q 100 m3/s, D 0.03 m, supply = self-formed load at S 2e-3, b_thr 35.6 m,
start at 1.5 S, valley narrowing linearly; 200 steps of 50 yr, tol 1e-10):

    valley B/b_thr 1.0->0.3: budget error max 1.247e-11 of supply; wall-bound 41 of 41; export/supply 1.0000000000;
                             max |S/S_inv - 1| 3.142e-10 (7 x "Newton did not converge to tol=1e-10")
    valley B/b_thr 3.0->0.3: NaN after step 1 ("invalid value encountered in divide", "Matrix is exactly singular",
                             Newton not converged, last change nan)
    capped B/b_thr 1.0->0.3: budget 1.217e-11; wall-bound 41 of 41; export/supply 1.0000000000; 4.828e-10
    capped B/b_thr 3.0->0.3: budget 3.628e-11; wall-bound 11 of 41 (first face 30); export/supply 1.0000000000;
                             4.843e-10; wall_bound == (b_thr >= B) on every face; b_thr/B either side of the
                             switch 0.9913, 1.0115 (14 x Newton not converged at tol 1e-10)

The failure (`gravel_below_threshold.py`): in "valley", 12 of 41 faces start below the threshold of motion
(tau*/tau*_c 0.83 to 0.88 on the first faces), where the Wong-Parker flux is exactly zero.
- Picard alone: does not converge, last change 68.3739 m after 500 iterations (tol 1e-10 and 1e-6 alike).
- default (auto): Newton retakes the step; `_newton_jacobian` takes p_eff = log(hi / lo) / log((1 + eps)/(1 - eps))
  on every face with S > 0, and on a zero-flux face that is 0/0 = NaN; the Jacobian is singular and the bed NaN.
  The run continues with a RuntimeWarning only.
"capped" is not affected: a self-formed channel sits at (1 + eps) tau*_c, so its flux is never zero for S > 0.
Proposals for AW (not built): (a) in `_newton_jacobian`, no tangent (p_eff 0) on a face whose flux is zero at
S (1 - eps), so a below-threshold face is treated as Picard treats it; (b) a NaN guard after a Newton retake that
raises rather than warns. Whether (a) converges here is not tested.

Convergence of the steps that work (`gravel_iterations.py`, the test runs, 40 steps of 500 yr, tol 1e-8): capped,
22 of 40 steps retaken by Newton, 2 ending with "Newton did not converge ... (last change 0 m)"; valley 18 and 2.
p_eff on the final faces: self-formed 1.1667, wall-bound 3.403 to 6.092 (capped) and 3.403 to 6.269 (valley).
Measurement: wall-bound gravel near threshold has p_eff well above 2, so the lagged conductance's contraction
-(p_eff - 1) exceeds one in magnitude and Picard cannot converge there (the mechanism of picard-junction NOTES
section 3); Newton converges those steps. The "last change 0 m" endings are a line search that stops at a <
2^-14 with no change; the budget closes to 1e-9 and the slopes to 1e-6 regardless (hypothesis: the rounding floor
at tol 1e-8).

Test `tests/test_gravel_width_modes.py` (added to the `valley-walls` subset): per-step budget with `step_weights`
(abs 1e-9 of dt x supply); regime of every face and steady slope against a prediction from the closure alone
(self-formed at S where B > b_thr, else the slope at which the fixed-width law on B passes the supply; rtol 1e-6),
capped with B/b_thr 3.0 -> 0.3 and valley with 1.0 -> 0.3; and the failure above as `xfail(strict=True)`.
Result: 2 passed, 1 xfailed (13 s alone). Bites (mutation, run, restored, `cmp`):
- head supply applied as 0.999 x Q_s_0 in `_face_terms`: 2 failed, 1 xfailed;
- "capped" evaluating the valley law (`_face_flux_law` always fixed-width): capped test failed, valley passed.

## Full suite and commits

`python tests/run_tests.py` at 4cc0f30: "all: 1035 passed, 0 failed, 1 skipped or expected to fail, in 348 s (78 files,
195 jobs, 8 workers)" (1027 before; +4 step ratio, +2 step weights, +2 gravel; the 1 is the gravel strict xfail).
pyflakes on the touched files: only the pre-existing unused `p` in `_assemble`.
Commits: 022bd10 (item 1 notes), 2bf35e0 + c9008dc (item 2 and its CHANGELOG), d1e341d (item 3), 436efd2 + 4cc0f30
(item 4 and the runner subset). Not pushed.

## Round 2 (main session, after merge of feature/dynamic-width at 388dba3)

AW's decision, relayed: the WIDTH rule, b = min(b_thr, B), "the widest the channel can be", and the flux of the
regime that width puts the channel in.

### Item 1, the fold: built

`TransportClosure.width_and_flux_in_valley(Q, S, B, intermittency, imposed=None, valley_confined=True)` returns
(b, wall_bound, Q_s): b from `fluvtree.width.select_channel_width` (self-formed width at |S|, limited to B, or an
imposed width), Q_s = `sediment_discharge` (the self-formed law) where the channel keeps its own width, else
`sediment_discharge_fixed_width` at b. `sediment_discharge_capped` and `effective_channel_width` (the DiffusionSolver
width modes) are its flux and its width; `FiniteVolumeSolver._width_and_flux` calls it (its unconfined branch with no
imposed width is unchanged). The self-formed regime uses the self-formed law, not the fixed-width law at b_thr, so
that the diffusion side (the Mississippi runs) stays bit-identical; the finite-volume side takes the rounding.

Hashes (`fold_hash.py`, 36 runs; before `fold_hash_388dba3.txt`, after the fold): unchanged except
    diff narrow sand R_h capped   951c6a24e5192d87 -> 09f720022331abb8, max|dz| 1.416e+00 m (the intended change)
    FV narrow sand                b21c683dda901555 -> 956d10bae0f2a7cb, max|dz| 5.329e-15 m
    FV narrow sand R_h            afa83d83e23daaf9 -> 88b6dfc0b5a2458d, max|dz| 3.553e-15 m
    FV narrow gravel              4fbbd01cdf43f9a1 -> f5a77f00629100ca, max|dz| 5.684e-14 m
    FV imposed width              90fd14ecb4cadb8d -> 3f1fc5b34a9cc064, max|dz| 3.553e-15 m
The 12 width-mode (Mississippi) hashes of width_hash.py are identical (ddca039d90f54612 ... 000478cde1f3a162), and so
are the same 12 with hydraulic_radius True (wide valley: no face where the rules differ), the narrow-valley diffusion
runs without R_h (sand valley/capped, gravel valley/capped), FV SandBed default and FV backwater.
With hydraulic_radius True, the one case that moves is "diff narrow sand R_h capped" (valley 3 b_thr narrowing to 1 %).
The FV round-off: self-formed faces now evaluate k_Qs I Q S^p, not the fixed-width law at b_thr (2e-15 relative per
face, `compare_rules.py`).

`solver_faces.py` after the fold: both solvers' face fluxes equal (max rel diff 0.000e+00) for sand, sand R_h,
gravel, gravel R_h (before: 1.7e-15, 8.4e-01, 3.1e-15, 3.6e+01).

Test `tests/test_one_wall_cap.py`: both solvers' face fluxes `np.array_equal` on one bed with both regimes (4
closures), and the R_h narrow valley (Q 10, S 2e-4, B 0.63 b_thr) held at the walls (capped flux == fixed-width flux
at B, which is smaller than the self-formed one; width == B). Bite, the fold stashed: 5 failed (all); with it: 5
passed. Related files (closures, width modes, network width modes, finite volume, width, hanging junction, backwater):
99 passed. Docs reframed: finite_volume module and `_width_and_flux` docstrings, width.py, the design note, CHANGELOG.

### Item 4 follow-up: the gravel NaN now raises

`DiffusionSolver.evolve` raises `NonFiniteBedError` (a FloatingPointError) when a step leaves any node not finite, before
writing the step to the network. Message on the gravel case: "the Newton solve of a step of 1.57788e+10 s left the bed
not finite at 41 of 41 nodes (first: segment 0, node 0); the step is not written to the network. At the start of the
step 12 of 41 downhill faces carried no sediment (below the threshold of motion of GravelClosure in
width_mode='valley'?); the slope derivative of the Newton retake is 0/0 there."
The strict xfail is now `test_valley_gravel_below_the_threshold_of_motion_raises_and_keeps_the_bed` (the error, and
the network's bed unchanged). Bite, the raise replaced by `pass`: "DID NOT RAISE", 1 failed; restored (`cmp`): 3 passed.
`step_hash.py`: identical to 369fc2b. Physical fixes stay proposals (above: no tangent on a zero-flux face; and the
Picard swing below threshold is not addressed).

### Round 2 full suite: one bit-reference test fails at round-off (question)

`python tests/run_tests.py` at b290127: "all: 1040 passed, 1 failed, 0 skipped or expected to fail, in 615 s".
Failed: `tests/test_scaled_depth.py::test_results_at_ordinary_discharge_are_those_of_the_iteration_in_h`, which
compares the EvolvingChannelSolver (a FiniteVolumeSolver) to the bit against hex values from 2726f1f. It passes at
388dba3 (checked on an archive) and fails after the fold: z_t at index 0 199.21923821421998 against ...993.
Measured over its 6 nodes: z_t max abs 2.558e-13 m (rel 3.6e-15), z_f 2.558e-13 m, b 1.705e-12 m (rel 2.3e-14),
h 1.188e-14 m. Cause: the head supply at S0 (`_head_supply` -> `_width_and_flux`) of a self-formed head is now the
self-formed law k_Qs I Q S^p, not the fixed-width law at b_thr; equal algebraically, 2e-15 apart.
Not changed by me (another area's frozen reference). Options: (A) regenerate that test's hex reference with the fold
(its "equal to 2726f1f" provenance then reads "equal to 2726f1f up to the fold's rounding"); (B) take the self-formed
regime's flux as the fixed-width law at b_thr in the one rule: the finite-volume and evolving-channel results stay
bit-identical, and the Mississippi (diffusion) width-mode hashes move at rounding instead.

Decision (main session): option A. The test's reference was regenerated in 4364d52 (reason and size in its message).
Full suite at 4364d52: "all: 1041 passed, 0 failed, 0 skipped or expected to fail, in 377 s (79 files, 196 jobs,
8 workers)".
