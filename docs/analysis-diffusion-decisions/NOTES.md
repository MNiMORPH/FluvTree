STATUS: IN PROGRESS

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
