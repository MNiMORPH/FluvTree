# Picard divergence at a hanging tributary junction: analysis notes

STATUS: COMPLETE (Phase 1 analysis; Phase 2 build on feature/picard-junction, section 11)

Branch analysis/picard-junction (worktree ~/models/FluvTree-picard), from 534a4f0.
Task: reproduce the divergence reported in docs/HANDOFF-valley-network-floor-backwater.md (issue log 2026-11-27),
find the mechanism with measurements, propose a fix.

## Log

### 1. Live reproduction (real case), 2026-12-07
Inputs copied read-only from MississippiTerraces `paleoflow/moose_lake_outlet/` to the scratchpad (`MT_ROOT` in
`real_case.py`). `repro_picard_divergence.py` at 534a4f0 prints exactly the handoff numbers:
node 73 +0.0 / +503.4 m, nodes 75-76 +205.5 / -179.0 m, node 77 -532.7 / +39.8 m (iterations 40->41, 41->42);
junction drop 42.4 m over 0.7 km.

### 2. Initial state (`initial_state.py`)
- Kettle (82 nodes, Q = 20,000 m3/s): nodes 40-46 sit on the floor (cover 0) with a rough floor (face slopes
  -0.0102 to +0.0157, four adverse faces); nodes 47-80 are an alluvial fill at S = 2.1e-4 carrying 3.9 m3/s,
  wall-bound (b_thr / B_v = 4.87); cover 5.7-64.6 m, floor jumping 240.68 -> 281.84 m between nodes 71 and 72.
- Last Kettle face (node 81 -> St. Croix[1] node 0): S = 0.0626, capacity 46,157 m3/s, b_thr / B_v = 3,695.
  Capacity ratio across the knickpoint face: 46,157 / 3.9 = 1.2e4.

### 3. Instrumented Picard (`diag_iterates.py <dt_yr> <n_iter>`), first step (backward Euler)
- dt = 10 yr: iterate 0 already puts 31 nodes below the floor (Kettle node 47 to 37 m below); iterate 1 sends
  St. Croix[1] node 3 to 1,569 m (change 1,310 m). Changes stay 30-530 m through 45 iterates; adverse-slope
  faces 7-33 per iterate, 4-32 of them flipping sign each iterate; 2-299 faces flipping wall-bound/self-formed.
- dt = 0.05 yr: converges to < 1 mm in 26 iterates. After iterate 8 no regime flips; successive maximum changes
  shrink by 0.53, 0.70, 0.58, 0.67, 0.61, 0.65, 0.63, 0.64, 0.63 with alternating sign (St. Croix[1] node 4).
  Measurement: this matches the analytic contraction of a lagged-conductance Picard in the flux-dominated limit,
  S_new = q / (K S_old^(p-1)), factor -(p-1) = -0.65 for the wall-bound exponent p = 33/20.

### 4. Iteration variants on the real dt = 10 yr step (`iterate_variants.py 10 <mode>,x 100`)
Residual R(z) = A(z) z - b(z) from the solver's own face assembly at z, divided by the storage Jacobian (meters);
convergence max|R| < 1e-6 m; cap 100 evaluations. "proj": iterate projected onto z >= min(floor, z^n).
Newton: Jacobian = Picard matrix + (p_eff - 1) * cond_g on each face (p_eff = d ln Q_s / d ln S of the active
branch), backtracking line search on ||R||_2 (halving, Armijo 1e-4).

| mode | converged | evaluations | max|R| first / last (m) | min(z - floor) (m) | max|z - z0| (m) |
|---|---|---|---|---|---|
| picard (current) | no | 100 | 2.137e+07 / 4.362e+07 | -25.451 | 210.58 |
| picard_proj | no | 100 | 2.137e+07 / 5.464e+07 | -0.000 | 23.23 |
| relax0.5 | no | 100 | 2.137e+07 / 5.484e+02 | -4.486 | 38.15 |
| relax0.5_proj | yes | 53 | 2.137e+07 / 6.761e-07 | -0.000 | 38.45 |
| relax0.3_proj | no (still falling) | 100 | 2.137e+07 / 1.564e-05 | -0.000 | 38.45 |
| newton | no (stalls) | 100 | 2.137e+07 / 5.410e+02 | -3.522 | 38.22 |
| newton_proj | yes, quadratic tail | 27 | 2.137e+07 / 1.502e-07 | -0.000 | 38.45 |

Measurement: two ingredients are both needed. (a) The bound: without it, iterates cross the floor, where g = 0 is
flat and the residual has no gradient back (relaxation and Newton both stall near 5e2 m with nodes 3.5-4.5 m
below the floor). The bound is exact, not a limiter: in a backward-Euler step a node with z^n >= floor cannot end
below the floor, since its outflow vanishes at h = 0 and its inflow is >= 0. (b) A contraction for the lagged
conductance: plain Picard with the bound still diverges.

### 5. Synthetic hanging junction (`synthetic.py`; 20 + 20 + 15 nodes)
Tributary Q = 20,000 m3/s on a fill at S = 2e-4 ending `drop` m above the trunk across a 0.7-km gap; floor
`relief` m below the bed, +-`rough` m node to node (seed 1); trunk and other branch floors 1000 m down; H = 1 m.
One backward-Euler step, max|R| < 1e-6 m, cap 100 (`/tmp` scan script, same `run` as section 4):

| drop | relief | rough | dt (yr) | picard | newton_proj | relax0.5_proj |
|---|---|---|---|---|---|---|
| 0 | 1000/30 | 0/15 | 10, 1 | OK 47-53 | OK 5-6 | OK 23-25 |
| 10 | 1000/30 | 0/15 | 10, 1 | OK 50-52 | OK 9 | OK 21-27 |
| 40 | 1000 | 0 | 10 / 1 | OK 54 / 54 | OK 11 / 10 | OK 26 / 35 |
| 40 | 30 | 0 | 10 / 1 | NO (5.7e3) / NO (4.6e7) | OK 9 / 8 | OK 42 / 38 |
| 40 | 30 | 15 | 10 / 1 | NO (1.3e9) / NO (1.0e6) | OK 18 / 17 | OK 59 / NO (8.5e5) |

Further, drop 40, relief 30 (evaluations): picard_proj OK 47 / 48 (smooth floor), NO / NO (rough);
relax0.6_proj OK 27, 27, 54, NO (rough dt 1); relax0.4_proj OK 46, 52, 61, 83.
Measurement: the divergence needs the large drop AND a reachable floor; with the floor out of reach Picard converges
(slowly, ~50 iterates, the -0.65 contraction of section 3). Relaxation converges only with a case-tuned factor.

### 6. Mechanism (`linearization_error.py 1`, synthetic drop 40, relief 30, smooth floor, dt 1 yr)
Per iterate, the flux the Picard linear model predicts at the solved iterate (F_lin) against the true flux there:
- it 0: knickpoint node 19 is cut to the floor (cover -0.32 m).
- it 1: face 19 -> 40 (the junction face): F_lin 11.8 m3/s, F_true 61,222.9 m3/s; lagged S +0.00003 -> solved
  +0.08025, cover -0.32 -> 46.94 m. The node filled 47 m behind a face the linear system saw as closed.
- it 2: face 18 -> 19: lagged S -0.0264 (adverse, conductance 0): F_lin 0, F_true 21,178.1 m3/s.
- it 3: face 19 -> 40 again: F_lin 0.9, F_true 42,136.3 m3/s; it 5-6: ten nodes below the floor; it 7: 83 m change.
Interpretation (hypothesis, consistent with every measurement above): the Picard conductance K(S) g(h_u) / S is
lagged, and it switches OFF at both of its zeros, an adverse slope (K = 0 for S <= 0) and a node on the floor
(g = 0 for h <= 0). The cover term kgp = K g'(h) linearizes g but multiplies the lagged K, so on the floor at a
near-flat lagged slope it is also ~0. At a hanging junction the capacity across the knickpoint face is 1e4 times
the fill's, so each linear solve sees that face either shut (fill tens of meters behind it) or wide open (cut to
the floor in one iterate), and alternates. Away from the floor the same lag gives the slow -(p - 1) oscillation.

### 7. Fix options, with costs (design; the choice is a proposal for AW)
A. **Under-relaxation + floor bound.** About 10 lines in `evolve`. Converges the real step (relax 0.5, 53
   evaluations) but the factor is case-dependent: on the rough synthetic dt = 1 yr step 0.5 and 0.6 fail and 0.4
   converges (83). Slows every step that Picard already converges. Not robust; not proposed.
B. **Newton on the full residual + backtracking line search + exact bound projection (proposed).**
   - Residual from the existing assembly, R(z) = A(z) z - b(z) (the cover terms cancel at the linearization
     point, so this is the nonlinear residual, in V-space); no second copy of the physics.
   - Jacobian = A(z) + (p_eff - 1) * cond_g on each face's 2x2 stencil, p_eff = d ln Q_s / d ln S of the active
     branch (5/6 self-formed, 33/20 wall-bound for sand; zero on adverse faces, where K = K' = 0). This includes
     the capped/valley switch (one-sided at the kink) and the taper (A already carries K g'(h)).
   - Bound: iterates projected onto z >= min(floor, src / time_diag) (src = b z^n - c z^(n-1) + source dt; Euler:
     z^n + source dt). Exact, not a limiter: below the floor the outflow is zero and the inflow non-negative, so the
     discrete step's own solution satisfies it; it is what lets Newton leave the flat g = 0 region.
   - Cost: ~60 lines, vectorized, in diffusion.py next to `_assemble_faces`; extra assemblies for the line search
     (assembly is the Python face loop, section 3.1 of the handoff). Exactness limits: a z-varying
     `ValleyGeometry` (dV/dz and B_v(z) not differentiated) and `dynamic_source` (lagged) make it inexact Newton,
     still globalized by the line search. Not for the active-set floor (floor_scale None), which stays Picard.
   - p_eff: by a log-ratio central difference of the closure's own flux law (exact to rounding on a power-law
     branch; the only error is within 1e-6 relative of the kink). An exact closure method (d ln Q_s / d ln S)
     would touch the closures; proposal: not now.
   - Defaults: Picard unchanged and first; Newton (i) on request, `iteration="newton"`, and (ii) as the retake of
     any step on which Picard (with `tol` set) did not converge, from z^n, so every step Picard converged before is
     bit-identical. With `tol=None` (fixed niter, GRLP comparability) nothing changes.
C. **Capacity capped at critical flow (Fr = 1).** A physics change, not a solver fix: at the junction face
   (S = 0.0626) normal flow is supercritical and the normal-flow capacity is not valid anyway. It would lower the
   1.2e4 capacity ratio but leaves both on/off switches (adverse slope, g = 0 on the floor), so it would not by
   itself remove the divergence. Separate decision for AW.
D. **Smoothing the floor to the grid scale.** Input preprocessing. Not sufficient: the synthetic case with a
   smooth floor (rough 0) still diverges under Picard (section 5).

### 8. Real-case trajectory, 60 backward-Euler steps of 10 yr (`trajectory.py 10 60 <mode>`; max|R| < 1e-6 m, cap 100)
| mode | unconverged steps | evaluations mean / max | wall (s) | final min(z - floor) (m) |
|---|---|---|---|---|
| picard | 60 | 100.0 / 100 | 173 | -25.451 |
| relax0.5_proj | 56 | 96.2 / 100 | 160 | -0.000 |
| newton_proj | 1 (step 4) | 16.4 / 100 | 158 | -0.000 |

Newton step 4 stalls at max|R| 3.0e-6 m: the largest residuals sit on exactly flat faces (Kettle nodes 78, 81 and
St. Croix[1] node 0 all at 260.7617 m, S = 0). The self-formed flux goes as S^(5/6), whose tangent is infinite at
S -> 0+, so the Newton model of those faces is wrong and the line search shrinks to 6e-5.
Two safeguards tried:
- `newtonpf`: a projected Picard step whenever the line search fails: converges that step in 30 iterates.
- `newtonmax` (proposed): tangent only where p_eff > 1, Jacobian = A + max(p_eff - 1, 0) cond_g. Basis: for
  p_eff <= 1 (self-formed, 5/6) the lagged conductance is a secant model that stays finite at S -> 0 and contracts
  monotonically (factor +1/6); for p_eff > 1 (wall-bound, 33/20) the lag oscillates (factor -0.65), which is where
  the tangent is needed.
Synthetic scan (all 18 cases of section 5): newton_proj 5-18, newtonmax_proj 9-20, newtonpf_proj 5-18 evaluations,
all converged.

### 9. BDF2 and the exact one-sided cover derivative
`trajectory.py 10 60 newton_proj 1e-6 bdf2` (first step Euler, then BDF2): steps 1-46+ all unconverged, residual
stuck at 1e-1 to 2 m, nodes 6.2-8.2 m below the floor. After step 0 cuts ~38 m, the BDF2 history
z_hist / time_diag = (2 z^n - z^(n-1) / 2) / 1.5 lies below the floor, so the BDF2 discrete solution itself lies
below it (the bound min(floor, src / time_diag) allows this, correctly for that scheme). Below the floor the true
dF/dz_u from the cover is 0 (g flat), but the assembly's cover term uses g' from above (1/H) there; in the Newton
Jacobian that term is wrong. With the exact one-sided g' (the K/H term removed on faces whose upstream node is
below the floor; `--exact-gprime`), 60 steps of 10 yr:

| mode | scheme | unconverged | evaluations mean / max | wall (s) | final min(z - floor) (m) |
|---|---|---|---|---|---|
| newton_proj | euler | 0 | 15.1 / 60 | 104 | -0.000 |
| newton_proj | bdf2 | 0 | 13.4 / 81 | 106 | -18.700 |
| newtonmax_proj | euler | 0 | 16.4 / 66 | 83 | -0.000 |
| newtonmax_proj | bdf2 | 0 | 16.4 / 76 | 92 | -18.700 |

For comparison (section 8): picard 60 of 60 unconverged. The -18.700 m under BDF2 is the BDF2 discrete solution
(the bound-preservation issue owned by the BDF2 work), not a solver error; it is worth passing to that work as a
measured case: 18.7 m below bedrock after a 38-m first-step cut at dt 10 yr.

### 10. Proposal (for AW; Phase 2 builds it on feature/picard-junction from the valley-wall merge)
Newton on the face-flux residual, inside `evolve` for width modes with no floor or the tapered floor:
- residual R(z) = A(z) z - b(z) from `_assemble_faces` (no second copy of the physics);
- Jacobian = A(z) + max(p_eff - 1, 0) cond_g on each face (tangent where the lag oscillates, p_eff > 1;
  the secant where p_eff <= 1, finite at S -> 0), minus the cover term on faces whose upstream node is below the floor
  (exact one-sided g');
- backtracking line search on ||R||_2; iterates projected onto z >= min(floor, src / time_diag);
- Picard stays first and unchanged; Newton retakes a step from z^n when Picard (tol set) does not converge, and is
  available directly as `iteration="newton"`. Steps Picard converged are bit-identical.
Regression test: the synthetic junction (drop 40, relief 30, rough 15, dt 1 yr, `synthetic.py`), which Picard fails.
Open: the runner's clear-water St. Croix onset (selftest check 5) not rerun here; the evaluation maximum (60-81 of a
100 cap) on the real case says the default `max_iter` for the Newton retake should be stated, not borrowed.

### 11. Phase 2: the build (feature/picard-junction, from c5c0bce, the valley-wall merge with the numpy assembly)
- 7413704 `DiffusionSolver`: `_newton_applies`, `_newton_jacobian`, `_newton_step` (vectorized; the Jacobian of
  section 10), and in `evolve` a keyword `iteration="auto"|"picard"|"newton"` (default "auto": Picard first, a
  step it does not converge retaken from z^n by Newton). The default and `max_iter` for the retake (the same
  `max_iter`) are my choices: proposals.
- 6cd309d `tests/test_hanging_junction.py` (synthetic of section 5, drop 40, relief 30, rough 15). Before the fix
  (c5c0bce) the step tests fail: "Picard did not converge ... last change 163.504 m" (dt 1 yr), "1036.29 m"
  (dt 10 yr); dV -564,941,765 against -3,843,049,526 m3 expected. After: 5 pass. The agreement test (Newton alone
  against Picard where Picard converges, 3 steps, < 1e-6 m) passes.
- Unchanged where Picard converged (`hash_converged.py`; 7 configurations, 5 steps each, Euler then BDF2):
  SHA-256 of the final bed identical before and after for all 7 (self-formed stencil niter and tol, capped tol and
  niter, valley tol, tapered floor tol, active-set floor tol), with 0 RuntimeWarnings.
- Full suite `python tests/run_tests.py`: 813 passed, 0 failed, 282 s.
- Real case through `evolve` (`real_case_evolve.py 10 60 <mode>`; 60 steps of 10 yr, Euler then BDF2, tol 1e-6):
  | mode | unconverged steps | wall (s) | min(z - floor) (m) |
  |---|---|---|---|
  | picard | 24 | 19 | -355.297 (worst -421.102, step 17) |
  | auto (default) | 0 | 28 | -18.700 |
  The -18.700 m under auto is the BDF2 discrete solution (section 9), owned by the BDF2 bound work.
- Note on provenance: the skills' runner (`run_network.py`, line 53) inserts the frozen ~/models/FluvTree/src at
  the front of sys.path. Phase 1 scripts therefore ran the frozen tree, which is at 534a4f0, the same commit as the
  unmodified analysis worktree, so those numbers stand. `real_case_evolve.py` imports fluvtree first and asserts
  the build tree.

### Open
- The runner's other report (clear-water St. Croix onset, 23 of 120 steps unconverged; selftest check 5) not rerun.
- BDF2 below the floor (18.7 m here, after a 38 m first-step cut) for the BDF2 bound work.
- Critical-flow cap (option C) is a physics question for AW, independent of this fix.

### 12. Newton takes the node-local Euler fallback at the floor (feature/newton-floor, from c5f57b8)
c5f57b8 merges feature/bdf2-bounds (node-local backward Euler where a BDF2 iterate leaves a node below a tapered
floor) and feature/picard-junction. The Newton path took the Euler set as Picard left it and never added to it.
- Fix (aedb5ac): after a converged Newton solve on a BDF2 step, nodes below the floor join the Euler set (Picard's,
  if Picard ran; the set only grows), the history is rebuilt, and Newton re-solves from its last bed. Keeping
  Picard's set rather than resetting it for the retake is my choice (proposal): it keeps auto's retakes bit-identical.
- Measurement before the fix: auto never undershot on the synthetic scan (drop 40/80, rough 15/25, dt 0.3-10 yr,
  6 steps; every Newton retake on a BDF2 step ended >= floor, because Picard's set covered the nodes). Newton alone
  (`iteration="newton"`, dt 1 yr) did: -10.826 m at step 2, 2 steps unconverged, -2.026 m after 4 steps.
- Test (c9de9fb, `test_newton_bdf2_steps_keep_the_bed_on_the_floor_and_conserve`): fails without the fix
  (-10.826 m below the floor at step 2), passes with it; the budget closes with the per-node weights.
- Hashes (`hash_converged.py`, 11 runs): 10 identical before and after (the 7 Picard runs; the junction under auto at
  dt 1 and 10 yr; newton at dt 10 yr); the one that changed is newton at dt 1 yr: 2 RuntimeWarnings and -2.026 m
  before, 0 and +0.002 m after.
- Real case (`real_case_evolve.py 10 60 <mode>`), lowest bed against the floor over the run:
  | mode | before: unconverged / lowest (m) | after: unconverged / lowest (m) |
  |---|---|---|
  | auto | 0 / -0.001 | 0 / -0.001 |
  | newton | 0 / -18.700 | 0 / -0.000 |
- Full suite: 817 passed, 0 failed (401 s).
- St. Croix clear-water onset (selftest check 5 setup, `stcroix_check5.py`, runner with adaptive halving): frozen tree
  (534a4f0) 35 halvings, 31 Euler retries, 156 s; this branch 24 halvings, 27 Euler retries, 14 s; 0 accepted
  unconverged and min(z - floor) -0.0000 m in both. On this branch no step raised a non-convergence warning; all 51
  failed attempts were the runner's own bound check (undershoot > 1e-6 m), with undershoots 1.02e-6 to 2.86e-3 m.
