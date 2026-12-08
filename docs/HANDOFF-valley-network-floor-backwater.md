# HANDOFF: valley-wall widths, the bedrock floor, and backwater (for a dedicated FluvTree session)

Written 2026-11-27 by the MississippiTerraces session (https://claude.ai/code/session_017F2gr3TrzeWtsrWdfFB51w) at AW's
request: "If this might take more work, please write a handoff that goes into the FLUVTREE folder." Read this, then
`docs/DESIGN-master-equation-capped-width.md` and `docs/NOTE-sand-braided-noncohesive.md`.

## 1. State of the branch (verified with git on 2026-11-27)

Branch `feature/valley-wall-width`, local only (never pushed; pushing needs AW's go-ahead), on top of
`design/master-equation-capped-width`, which sits on `main`. `main..HEAD`, oldest first:

| Commit | Change |
|---|---|
| ddb5dc7, db18811, cc8fd5e | design notes (master equation, width cap; sand braided rivers) |
| 382c687 | closures: fixed-width (valley-wall) Engelund-Hansen flux Q_s = k_w Q^1.7 b^-0.7 S^1.65; capped flux = max of the two |
| 40afff7 | DiffusionSolver `width_mode` 'valley' / 'capped': conservative face-flux assembly (default stencil untouched) |
| df08975 | SandBed / DiffusionProcess pass `width_mode`; a closure without a fixed-width law is refused |
| b533c32 | docs |
| 1814368 | non-erodible floor (segment field `z_floor`): active set with explicit sediment bypass |
| 0bc5670 | no transport up an adverse bed slope (a bedrock sill above a near-flat reach had sent sediment upstream) |
| 7173798 | tapered floor `floor_scale=H`: cover factor g = 1 - exp(-h/H) on face capacity, Newton-linearized in z_u |
| 078ab29 | tests on a confluence network (conservation with GRLP junction areas computed from the grid) |
| 1ac8979 | test: a switched-off tributary (Q = 0, S0 = 0) carries nothing; committed FAILING (rounding-level dV) |
| f40bf2e | fix of that test (off-grade start); it then no longer caught its mutation (junction aggraded, face adverse) |
| 5f6dfdb | test corrected again (off branch 10 m above the junction): passes, and fails under the mutation |
| c1923e5, 35ffafa | this handoff |

Tests: 133 pass (`/home/awickert/anaconda3/bin/python -m pytest -q`), verified 2026-11-27 after 5f6dfdb. Every new test was shown to fail under a targeted
mutation. Lint: one pyflakes warning (`p` unused in the default stencil's `_assemble`), pre-existing.

Used by: MississippiTerraces `paleoflow/mississippi_20ka/`, `paleoflow/mississippi_incision/`, `paleoflow/minnesota_valley/`
(a 1,595-node Big Stone Lake -> Thebes Gap domain), and the skills `~/.claude/skills/river-valley-network` and
`valley-geometry-from-dem` (`assemble_network.py` builds FluvTree networks of valleys).

## 2. Is this too much for one research session? (AW's question)

The edits so far are moderate (about 400 lines in `solvers/diffusion.py` and the closures, all behind options) and each came
with tests. But they were made inside a long research session whose main job is the Mississippi terraces; the solver work
competed for attention with the geology, and two bugs (uphill transport at sills; non-convergent lagged cover factor) were
found only when the research domain hit them. The three items below are structural. They belong in a dedicated FluvTree
session that owns the design, with the research session using FluvTree only through its public options.

## 3. Open work, in the order I would do it

### 3.1 Make the face assembly fast (prerequisite for grids and MCMC)
`_assemble_faces` loops over faces in Python (~1,600 faces): about 70 s per 1,000 model years on the full domain at 5-yr
steps. Build the COO triplets with numpy (fu/fd index arrays, `np.add.at` for the diagonal) and drop the loop; expect
10-50x. Keep the confluence/land-area logic and verify bit-for-bit against the loop version before deleting it.

### 3.2 Bedrock floor and its transition
- Keep one mechanism. The taper (`floor_scale`) is smooth, conservative by construction, and needs no active set; the
  active-set path (explicit bypass) is harder to converge. Proposal: make the taper the floor and retire the active set
  (or keep it only as a limiting case, H -> 0).
- Make the taper principled (AW asked how to defend it). g(h) is the fraction of bed still carrying mobile alluvium when
  cover above the floor is h; if bedrock-surface heights above the reach minimum have CDF F, then g = F. Exponential F
  (maximum entropy for a positive height with known mean) gives 1 - exp(-h/H), H = mean bedrock relief; a uniform F gives a
  linear ramp to a macro-roughness height. Allow a user-supplied g (or F) per node. Literature to verify before citing:
  Sklar and Dietrich 2004, Turowski et al. 2007, Zhang et al. 2015 (MRSAA). Valley-scale relief from the Naylor 250 m
  bedrock surface: Minnesota median 6.5 m, St. Croix 12.9 m (coarser than bedform pockets).
- Extend to `ValleyGeometry` (z-varying width): currently `z_floor` requires the rectangular valley.
- Bedrock erosion itself (floor lowering by a stream-power or abrasion law with cover) would join this to
  `ENHANCEMENT-mechanistic-bedrock-erosion.md`.

- Two robustness findings from the skills' runner (2026-11-27, 20,000 m3/s clear-water onset on a steep St. Croix):
  (1) Picard did not converge on 23 of 120 steps at dt 10 yr (90 of 600 at 2 yr); under-relaxation or a Newton step on the
  slope part would fix this inside the solver. (2) BDF2 is not bound-preserving: with no outflow (cover factor 0) a node
  still drops by the extrapolated trend, (3/2) z = 2 z^n - (1/2) z^(n-1) + inflow, and a converged step left the bed 0.30 m
  below bedrock. Switch to backward Euler where the cover is thin (or limit the history term). The runner
  (`~/.claude/skills/river-valley-network/scripts/run_network.py`) works around both by undoing and retaking steps.

### 3.3 Self-formed <-> imposed (valley-wall) width
- Now: per face, Q_s = max(threshold-width flux, fixed-width flux on the valley width): continuous in Q_s, kinked in
  dQ_s/dS. Picard handled it in every run so far. The master-equation unification (design note) is still open.
- The nonlinearity matters for forcing: the wall-bound flux goes as Q^1.7, so a mean discharge and a flood carry different
  loads; intermittency or a flow-duration integral (sum over discharge classes of I_k Q_k^m) is the honest way to force it.
- Gravel has no fixed-width law (Wong-Parker on a fixed width is an excess-stress law and needs a roughness choice).
- `Q_s_0` is one scalar for all heads; per-head supply goes through `S0` lists or `source` fields. A per-head `Q_s_0` would
  help networks.

### 3.4 Backwater hydraulics (AW: "a bigger change ... might require working directly inside of FluvTree")
Where it matters: the backwater length L_bw ~ h / S is about 5 m / 1.5e-4 = 33 km here. Normal flow is fine over most of a
1,600-km network, but not within a few L_bw of base level, lakes (Lake Pepin), confluences with a large tributary,
bedrock sills (Keokuk), and abrupt valley narrowings where the flow becomes wall-bound.

My recommendation keeps most of the GRLP/SRLP efficiency:
- **Friction slope in place of bed slope.** Every closure is really written in the energy slope S_f; normal flow sets
  S_f = S. Add a pluggable hydraulics step: `NormalFlow` (default, S_f = S, exactly today's solver) or `GraduallyVaried`
  (standard-step or Runge-Kutta integration of dh/dx = (S - S_f)/(1 - Fr^2) upstream from each control, quasi-steady per
  step, O(N)). The transport law becomes Q_s = k Q S_f^p (and the self-formed width b(Q, S_f)). In the implicit solve,
  keep the conductance form with the ratio S_f/S lagged in Picard: one O(N) sweep per Picard iterate, small next to the
  sparse solve. The linearized diffusion structure survives; only the coefficient changes near controls.
- **Analytical anchors stay.** Normal flow is the S_f = S limit, so every current steady state and test is a special case
  (test: GVF switched on over a long uniform reach reproduces normal flow). For a wide rectangular channel there are
  closed-form backwater curves (the Bresse function for Chezy; Chow's varied-flow function for Manning) to test the sweep
  against. Small departures relax exponentially over L_bw (linearized backwater), which gives analytic corrections at a
  control for steady profiles.
- **What breaks and must be designed.** The threshold-width closure fixes bed stress at (1 + eps) tau_c; in a backwater zone
  the depth exceeds normal, so a self-formed channel there must be restated (b from Q and S_f, or deposition until S_f
  recovers). Supercritical reaches (Fr > 1) need the sweep direction switched. Confluence junction conditions (equal water
  surface) are needed in the sweep.
- **Not recommended for kyr runs:** full Saint-Venant (as in MississippiTerraces `lake_wisconsin_flood_1d.py`); keep it for
  single floods.

## 4. What the research session still needs from FluvTree, soonest first
1. Vectorized face assembly (3.1): a 3,500-yr run takes about 4 minutes; grids of tens of runs are already slow.
2. A decision on the floor mechanism and H (3.2).
3. Per-head sediment supply (3.3).
4. Backwater near Lake Pepin, Keokuk and Thebes Gap (3.4), when the research reaches those questions.

## 5. Hand-over of the branch (2026-11-27)

The MississippiTerraces session made its last FluvTree code or test change at 5f6dfdb and will make no more; AW asked
that the FluvTree session not edit until told, to avoid conflicts. From here on that session owns the branch. Further issues
found in research runs will be appended below as dated entries (documentation only).

### Issue log (appended by the research session)
- 2026-11-27: Picard non-convergence and BDF2 floor undershoot (section 3.2); worked around in the skills' runner.
- 2026-11-27: FluvTree accepts Q = 0 on a segment (switched-off spillway) with S0 = 0 at its head: tested (5f6dfdb).
- 2026-11-27: **Picard diverges at a hanging tributary junction.** Network: Minnesota-Mississippi + St. Croix +
  Moose Lake-Kettle (MississippiTerraces `paleoflow/moose_lake_outlet/network_outlets_net.json`). While the Kettle branch was
  switched off (Q = 0), the St. Croix trunk cut down, leaving the Kettle's last node 42.4 m above the confluence node over
  0.7 km (slope ~0.06). Switching 20,000 m3/s onto the Kettle, Picard iterates swing by hundreds of meters (nodes 73-77 of
  that segment: +205, -179, +503 m between iterations 40-42) and do not converge even at 0.05-yr steps: the skills' runner
  logged 7,631 halvings and 7,676 steps accepted unconverged over 1,200 yr, and the Kettle ended 0.59 m below bedrock.
  Reproduce: `python paleoflow/moose_lake_outlet/repro_picard_divergence.py` from the MississippiTerraces repo root
  (FluvTree at 5f6dfdb). Likely causes (hypotheses): a lagged-conductance Picard on a capacity that is enormous at that
  slope (Engelund-Hansen ~ S^(5/6) self-formed, S^1.65 wall-bound) and switches with the regime, plus the adverse-slope cut-off
  and the cover factor near bedrock spikes (bedrock floor in the lower Kettle varies by tens of m between 1-km nodes).
  Directions: Newton on the slope part or under-relaxation; a knickpoint treatment (capacity capped at critical flow, Fr = 1,
  where normal flow is not valid anyway); smoothing the floor to the grid scale. Research side: avoid hanging junctions in
  initial and switched states until this is fixed.
- 2026-11-27: **BDF2 is not bound-preserving at the floor** (detailed in section 3.2): a converged step left a node 0.30 m
  below bedrock; the runner retakes such steps as backward Euler. Asked for: a bound-preserving time step where cover is thin.
- 2026-11-27: **No public per-step head supply.** S0 / Q_s_0 are fixed when the solver is built; a head whose supply must
  change every step (emulated upstream reach, q(t) by Duhamel convolution) had to enter through the `dynamic_source` hook.
  Asked for: a supported, implicit per-head supply. Also: a sediment budget over a run is off by 1.1e-3 (relative) with
  BDF2 but 7.1e-13 with backward Euler (skills' runner, `"scheme": "euler"` option), so BDF2 bookkeeping of sources deserves
  a check.
