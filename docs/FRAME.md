# HANDOFF (2026-12-07, evening, before a compaction): READ THIS FIRST

The session runs on Opus 5.5 (Fable usage spent). Everything needed is here and in git.

- PLAN AFTER THE STEP-LENGTH WORK (AW, 2026-12-08): "After we complete this component of the work, I
  think that we should merge our current work into the main branch. once this is all merged, I believe
  that we should tag a version number less than 1. We need not and should not make a release. Then we
  will follow your door 3 to create the single Jacobian." Order: finish step length -> precision work
  on what is adopted (relief floor, part error) and merge into feature/dynamic-width -> push, PR and
  review -> merge to main -> version bump (pyproject, CITATION.cff, CHANGELOG; now 0.0.1.dev0, no tags)
  -> annotated tag < 1. NO GitHub release (no Zenodo DOI). Push, merge to main and tag each need AW's
  word in the message at the time. Then door 3 (docs/DESIGN-coupled-implicit-engine.md); its open
  questions come back then.
  AUTHORIZED (AW, 2026-12-08, current message: "Order: do these and in that order. You have my full
  permission." ... "4. Yes. You have my word."): (1) merge relief floor into feature/dynamic-width, then
  the analysis notes (time scales, growing mode, junction mode); (2) both tiers; (3) FRAME, CHANGELOG,
  door-3 handoff; (4) push feature/dynamic-width, PR, merge to main keeping history (no squash);
  (5) bump to 0.1.0 and annotated tag v0.1.0. NO GitHub release. NO code review ("We need no code
  review. The code is messy. But we need to close some steps to open others."). feature/part-error
  stays on its branch. feature/bankfull-start: AW asked what it is (answered); out unless he says in.
  BANKFULL START (AW, 2026-12-08): the default "in principle", but not for v0.1.0. When the backwater
  work reopens: rerun it with the relief floor on, settle the drowned outlet, then make it the default.
  AW clarified: "this component" = the current flow / flow+morphodynamics solver work ("There is more
  to come, of course"). The goal of door 3: "I want the SRLP, GRLP, Stream Power, and Fixed Bedrock
  options to all be able to work together in a single solver, in any combination, to the point that I
  can produce runs on the Whitewater River valley to demonstrate FluvTree." Only after that, back to
  backwater hydraulics and dynamic channel adjustment.

- WORK QUEUE (AW, 2026-12-08: "Save this whole list. I will be back in 8 hours. Continue working on items
  through it."). In order; merge each only with both tiers passing (8 workers); no push, no merge to main.
  1. Switch to "section" (agent abad0e76a5f72ece8, ~/models/FluvTree-section-default): check its account of
     the system's stability (modes, what damps each, whether n predicts the measured damping) against its
     runs; check every moved test; merge.
  2. Reruns with today's code, runs only: (a) the bankfull start (bank heights alternated; does the fitted
     weight, with "section", remove it?) in ~/models/FluvTree-bankfull-rerun (analysis/bankfull-rerun, today's
     code merged in at 6a8d097, bankfull tests 15 pass); (b) the F_jump floor anchor with relief. Report
     each before proposing a change.
     DONE 2026-12-08: (a) bankfull rerun (analysis/bankfull-rerun, notes there): fitted weight cuts the
     alternation to a quarter; relief 0.1 m + "section" smooth (0 flips); -0.3 m level raises (old too).
     (b) F_jump with relief: resolved by the floor's anchor change (all reliefs converge, right branch).
  3. A cap on bed change per step (HEC-6 1 ft or 10 % of depth; Delft3D 0.1 m) behind a switch, off;
     measured against the 200-step answers on the Y and the short fills, with cost; result to AW before
     any default.
     OUT: agent a69fac1c1ffaf98c6, ~/models/FluvTree-bed-cap, feature/bed-change-cap (diagnostic first).
     ITEM 3 DONE (merged, `_bed_cap` private, off): bed change over depth per part separates good from bad
     (< 0.064 good, > 0.11 bad); the bed Courant number does not, and goes negative (to -4) at the bank top,
     a growing mode at any step length. Error falls with the cap but no better than equal steps of the same
     count; sand long run 6.5x parts, closer to converged; filling gravel 76-148x parts, no gain. NOT a
     default (agent's and my recommendation). Note: the tests' year is 3.15e7 s, scripts' 3.15576e7.
     ITEM 1 DONE: "section" merged as the default (both tiers pass: 1131 in 140 s, 41 in 178 s). Two flows keep
     "exact". n > 0 is the exact linear condition for damped depth departures and the odd-even bed mode;
     over the banks it is necessary, not sufficient ("exact" turns the bed mode over at 0.8 and 1.6 cm with
     n > 0; "section" G 0.47-0.87). Floor fixed (quadrature split at every e = 0; scan finds the 2.7-mm range).
     COST: default tier 80 -> 140 s (section's secants; test_scaled_hydraulics 65 s, fixed-channel jobs 50-57 s).
  4. Re-pin the light-Y test where the alternation shows: 20 short steps, at most one reversal along the
     creek; fails under the old weighting; no larger than needed.
     ITEM 4 DONE (8b08864): default-tier test, light Y 20 steps over 0.1 yr, 0 alternations under "section",
     fails with "exact" (2), 1.5 s. EXTRA (mine, autonomous): the default tier slowed 80 -> 140 s with
     "section": profile and speed up the section length's evaluation, results unchanged to round-off.
     EXTRA DONE (4e0e459, merged feature/section-speed; agent a369cb57dd38b66fd, notes in
     docs/analysis-section-speed/NOTES.md): the secants' depths in one stacked call, E and S without the
     geometry's derivatives, the initial channel's width search without the floor, the floor's corner
     halving stopped at its fixed point, quadratures only where the floor acts. Bit-identical (agent: 432
     depth arrays, light Y sha256; old path kept as `_section_fast = False`, tests/test_section_speed.py).
     Both tiers pass (mine, 8 workers): default 1183 in 87 s (was 140 s), long 43 in 167 s. Run tests with
     the anaconda python: the system python's numpy 1.26.4 differs by one ulp and fails 3 bit-identity tests.
  5. The next evolve cost: diagnose why Newton solves fail (two-thirds of the work in one case); any fix
     that changes results goes to AW first.
     OUT: agent aced1cffafe5e8e14, ~/models/FluvTree-newton-fail, analysis/newton-failures (analysis only).
     ITEM 5 DONE (notes merged): failed solves = 67-97 % of residual evaluations; every failure converges
     on a shorter part. Causes: width relaxation's rate zero below gravel's threshold then a 10-m jump
     within 1e-5 m of depth (92 % of case A); a cell's bank pinned at 1e-13 to 5e-10 m while filling (49 %
     of D), with the fill forecast not capping the doubled part; sigma at dry floodplain nodes, double root
     at zero (42 % of C); E near-singular. No Jacobian error. Proposals FOR AW (all but one change
     results): stop a solve after <10 % progress in 5 iterations (A bitwise same, -78 %; C-E change, z_t
     up to 6 m at single nodes: CAUTION); cap doubling by the fill forecast; close a pinned cell in the
     solve; width relaxation seeing the rate between b_old and b_eq (model change); regularize |sigma|.
     Item 4 waits on item 1 (the light-Y test under the new default).
     REFERENCE BY STEP LENGTH (AW asked, 2026-12-08; NOTES section 7): against K equal steps per step,
     the stall rule is wrong where it differs by meters (E: 10 tributary cells never form a channel,
     6.5 m; C 0.93 m vs 0.025 m); NOT to adopt as is. E has no reference: births move up the
     tributary by alternate nodes and their order changes with part length; 5-yr steps form
     channels 10-35 yr late.
     RELIEF FLOOR (AW, 2026-12-08: the vertical scale of small-scale topography is the floodplain
     relief s; a channel cannot fill below it; width b_r unknown, let trials measure it; Case E's
     river): OUT to an agent, ~/models/FluvTree-relief-floor, feature/relief-floor. Floor on bank
     height and width held smoothly in the Newton solve, private, off; s = 0 bit-identical. Trials:
     Width floor b_r = 20 s (AW: "None of these decisions seems particularly meaningful, so as a
     default, which is arbitrary but intentionally so, have the width be 20 times the depth.").
     E 3-cell check, then E over s 0.02/0.05/0.1 m at b_r = 20 s, K 1-256; one width check at
     s 0.05 m, K 256 (b_r 244 s, 1 km).
     RESULT (feature/relief-floor, fbf857b; not merged): 31-cell E, s 0.05 m, b_r 1 m: K = 1, 4, 16, 64
     agree to 4 mm, no births or erasures, channels grow from the first part; K = 256 alone departs
     0.74 m (in all segments, also without the floor). AW: "I believe that we found our answer in this
     relief floor"; the 0.7 m is for later. Precision work (tiers, bites, other s) not done yet.
     STEP LENGTH (AW, 2026-12-08, "Going through your steps 1-4"), three agents, each stops after its
     decisive result: (a) part length from an error estimate, ~/models/FluvTree-part-error
     (feature/part-error): E with the floor at dt 5/20/60 yr should land on the plateau; (b) the
     K = 256 growing-mode hypothesis by eigenvalues, ~/models/FluvTree-growing-mode; (c) time scales
     per case and plateau checks of C and D with the floor, ~/models/FluvTree-time-scales.
     RESULTS (all three stopped after the decisive result; analysis branches, nothing merged):
     (c) time scales: step error follows what is changing (D: one channel filling in 0.0024 yr), not
     the fastest relaxation (E plateaus at 5-yr parts though width/bed relax in ~0.02 yr); D with the
     floor converges at first order (1.00, 0.27, 0.054 m vs K 64); C nodes 6-7 jump (two-flow roots).
     (a) error control (feature/part-error, `_part_error`, off): parts ~0.012 yr at any dt, lands on the
     K = 256 side, z_t 0.8-1.1 m off the plateau, 10x cost: FAILED the decisive test; keep off.
     (b) eigenvalues (analysis/growing-mode): growing oscillatory width-bed modes, lambda ~ 6 +- 14i /yr
     (period 0.44 yr), at tributary 0's junction (nodes 22-30, full banks), damped by BE parts longer
     than 0.050 yr; K 64 map also has a transient sign-flipping mode at node 30's width (mu -2.67 at
     0.078 yr, gone by 0.31 yr) and mu 1.19 at node 60 (stripped tributary, channel still growing). The
     plateau (K 1-64, 4 mm) is empirical, not proven by the linearization. Junction mode: for later.
     JUNCTION MODE TRACED (analysis/junction-mode, docs/analysis-junction-mode/NOTES.md): NOT the
     junction. A single steady uniform reach grows the same cluster (6.40 +- 13.8i /yr, floor off).
     Width law at fixed cell volume: widening puts bank material on the bed, the water surface (held
     from below for waves shorter than the 33-km backwater length) barely follows (p = 0.926), the
     channel shallows, bank stress rises, the bank widens more. Loop gain G = A_bb + (H/b) A_bt =
     +5.8 /yr tracks the growth on dx 4/2/1 km (4.1/5.8/6.8 vs max Re 5.6/6.4/7.2): growth rises with
     refinement (ill-posed for short waves). Banks of 0.7 yr: stable. Fix is AW's physics choice (agent's
     option: bank law sees a reach-scale stress). For the dynamic-channel phase; note in v0.1.0's
     known issues. AW (2026-12-08): a real finding (rivers do this; perhaps dynamic stability rather
     than a route to braiding, his impression); recorded in docs/NOTES-for-publication.md. For FluvTree:
     "integrate across these fluctuations and focus on the larger response to external forcing without
     internal oscillations" (to design in the dynamic-channel phase).
     AW's CHOICE (2026-12-08): keep the time-step filter and state it: "the time steps should be noted to
     need to be long enough to dampen oscillations. Shorter time steps could result in a warning. Or:
     could be a decision that the user wants to investigate these oscillations themselves." So: a
     minimum part length tied to the oscillation's time scale, a warning below it, and a user switch to
     resolve the oscillations on purpose. v0.1.0: document it (README, CHANGELOG known issues). Build
     the warning and switch in the dynamic-channel phase (needs a cheap estimate of the critical part,
     2 Re lambda / |lambda|^2, 0.050 yr in case E).
     DEFAULT RELIEF (AW, 2026-12-08): "Let's default to 0.1 m floodplain elevation variability." For the
     even shape s is the half-amplitude (ground over bank top +- s); s = 0.1 m -> floor 0.1 m, width
     floor 2 m. Changing the default re-pins tests and goldens: do it in the relief floor's precision
     work before the merge.
     DEFAULTS BUILT (feature/relief-floor to 8de89fa): 0.1 m relief and the floor on by default, both
     tiers pass (1192, 43). CORRECTION to "K 1-64, 4 mm" above: that was each run's end distance from
     K 256; against each other they end within 17 mm and differ by up to 0.49 m on the way (relief-floor
     NOTES P2). STALL FOUND: the 0.1 m default stalls on small rivers (Beaver-scale reach, H 0.43 m).
     Cause (NOTES P8): the centered ("even") shape puts half the floodplain below the bank top, wet at
     bankfull, carrying 55% of the water; the start is 6.82 m wide against 15.04 m flat and a false
     control sits just below the bank top. Ground above the bank top (monkeypatch _bands(x - s)) runs:
     b 15.0377, two 1-yr steps done, floor on and off.
     AW's DECISION (2026-12-08): "Ground above bank top makes sense. Keep the channel min seed. And keep
     the floodplain elevation variability." Ground over [bank top, bank top + 2s], s = 0.1 m, floor kept.
     Being built on feature/relief-floor (NOTES P9); phase 1 = decisive runs (Beaver, gravel confluence
     with fit, case E), then tiers and re-pins, then the merge order resumes.
     DONE (2026-12-09): shape built (c6ef32f), stalls gone (Beaver 1 part per 1-yr step, b 15.0377;
     gravel confluence with fit 1 part); floodplain Froude number on the hydraulic depth (cd05271);
     test-order coupling fixed (467733d); relief not counted as sediment (AW: left as it is). Merged
     relief-floor and the three analysis branches (5b3b723..d25a191); both tiers on the merge: 1194
     passed in 117 s, 43 in 240 s (-j 6). CHANGELOG known issues (bf789d4); door-3 handoff
     docs/HANDOFF-door3-coupled-engine.md (c7130ad). AW (2026-12-09) renewed: "You retain my
     permission to push and tag." Next: push, PR, merge to main (no squash), bump 0.1.0, tag v0.1.0.
  6. Keep FRAME current, granular commits, a short report per step.
  NOT TOUCHED (AW's): exchange-cost ramp in the solver, interface shear, two-water-surface law; the
  creek-head filling and the three-level width design (morphodynamics); PR and review before main; pushing.
- WORKTREE AND BRANCH: `~/models/FluvTree-backwater`, branch `feature/dynamic-width`. PUSHED to origin
  (MNiMORPH/FluvTree) up to b2e6562; about 55 LOCAL commits since then, NOT pushed (push only on AW's
  word in the current message; the hook needs `CLAUDE_ALLOW=push` once he has said so).
  `~/models/FluvTree` is FROZEN (feature/valley-wall-width): never switch or edit. Other worktrees: one
  per agent branch (`git worktree list`); merged ones can be ignored; not deleted (AW has not said to).
  Local backup branches `backup/*` hold the tips before each risky merge or rebuild.
- TESTS: `/home/awickert/anaconda3/bin/python tests/run_tests.py` (736 passed at e2b33bf);
  `--width fixed`, `--width dynamic` select modes.
- RULES: `~/.claude/CLAUDE.md`; memory in `~/.claude/projects/-home-awickert-models-FluvTree/memory/`
  (BRIEF answers; one step per turn; do not grow a list he is closing; name the width mode; downloads
  go to the external drive `/media/awickert/wakpa/FluvTree-data/`, mount with
  `udisksctl mount -b /dev/sda`; stage ONLY named paths, never `git add docs`: agents write there).
  Commits end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and the Claude-Session line.
- PHASE: dynamic width; AW (2026-12-07): "Let's solve the flow problems now and then move to
  morphodynamics next."
- BUILT AND MERGED TODAY (all options OFF by default; defaults bit-identical):
  criticality judged per part (`_froude_parts`; solve_flow's froude_channel, froude_floodplain);
  two flows sharing one water surface (`flow_parts="two"`; unknowns h and sigma = Q_f / K_f);
  floodplain relief working again (private `_floodplain_relief`); the split's friction weight
  (`s.split_weight = "fitted"`, lambda = [phi (K_c/A_c)^2 + (1-phi)(K_f/A_f)^2]/(2 g)); a trial
  avulsion reset (`_reset_rate`, did not help); the bedrock session's stream power (merged), notes,
  design proposal and Gabel note. NOT merged: feature/bankfull-start (bank heights alternate; waits on
  the depth weight).
- AGENTS OUT (when each reports: check, merge ONE AT A TIME with --no-ff, run the full suite, record):
  a64d9ca79a5f1bd48 floor per part (~/models/FluvTree-floor-parts, feature/floor-per-part);
  depth-weight PROPOSAL IN (docs/analysis-depth-weight/PROPOSAL.md, merged; nothing in src): 6 decisions
  for AW (which length for r_h: the system's eigenvalue lam_h, or h/(kappa S) which is 5-26 % long in
  bank and up to 14x over banks; modal projector or S_bar; lagged or state-dependent weights; mirror
  removed when the split weight is on; in bank two flows then differ from the divided channel at
  friction_fit by up to 2.1e-3 m; class attribute now). Risk: a double solution at +0.5 m on the Y.
  AW approved ALL six (2026-12-07: "I agree with all of your decisions. I note the risk of the two
  discrete flow solutions."): BUILD agent a57a338f2a3293ad2 out, worktree ~/models/FluvTree-depth-build,
  branch feature/depth-weight-two-flow (from f3af61f), notes docs/analysis-depth-weight/BUILD.md.
  FLOOR PER PART REPORTED COMPLETE (feature/floor-per-part, 8cf1d52; agent's numbers: fixed-channel
  with fit 107/108 converge, against 88 for two flows unfloored and 108 for the divided floor; evolve
  fifth step and cobble still stall). Merge into dd0ab8a CONFLICTS (6 hunks: relief, split weight,
  level, scaled landed since its base); merge aborted here; agent resumed to merge dynamic-width INTO
  its branch and resolve every combination (works with a test, or refused with a test).
  Floor-per-part agent first stopped unfinished: its tree committed as checkpoint b37ff99, agent resumed to
  finish (defaults, suite, notes). Its runs: the flow solve converges where it did not (sheet, F_break,
  F_jump at 10 m); the step-5 and cobble evolve cases still stall or fail.
  LEVEL+SCALED MERGED (152731d): two flows with junction="level" (only the channel row ends on the
  junction section; trunk's first node a head of the split: AW to accept) and hydraulics_form="scaled"
  (2.4e-13 m of plain). Open: evolve with level under two flows refused; split_weight fitted with level
  refused; phi > 1 at the creek's last node at +1 m.
- DIFFUSION SOLVER IN PARALLEL (AW: "do the handoff + BDF2 + coupling in the new branch"): agents
  ac36f1c923c32cdbe merge of feature/valley-wall-width into feature/valley-wall-merge
  (~/models/FluvTree-valley-merge, from cf6789e) then face vectorization; ae894bf1c3d3bc905 BDF2
  (diagnose in ~/models/FluvTree-bdf2, build on feature/bdf2-bounds from the merge);
  a49d8e7207b998764 Picard at the hanging junction (~/models/FluvTree-picard, build on
  feature/picard-junction). Notes: docs/analysis-valley-merge, analysis-bdf2, analysis-picard-junction.
  VALLEY-WALL MERGE IN (feature/valley-wall-merge: merge c0d21a7, numpy face assembly e409da9
  (bit-for-bit with the loop, 48 cases; assembly 14.50 -> 1.75 ms, run 7.41 -> 1.77 s on the 1,917-node
  network; agent's numbers), notes c5c0bce; suite 760 passed; defaults hash-identical to dynamic-width;
  width modes hash-identical to their branch). FOR AW: delete the loop; gravel in width modes (untested);
  process-layer defaults (tol 1e-4, hydraulic_radius False); supply_from_slope uses the head face's law;
  two implementations of the wall cap (FiniteVolumeSolver and capped mode). NOT merged into
  dynamic-width yet. BDF2 agent resumed for Phase 2 from c5c0bce; Picard agent told.
  AW 2026-12-08: "It sounds like 'section' is the more physical answer. Switch to using it." Agent
  abad0e76a5f72ece8, ~/models/FluvTree-section-default, feature/section-default from 94186aa: floor fixed
  for "section", the three tests, scaled/two-flow paths decided (a default must never raise), docs.
  LITERATURE IN (both committed): no code solves bed and flow in one implicit system, so none meets this
  pattern head-on; they sidestep with explicit bed steps, upwind faces and a cap on bed change per step
  (Delft3D 0.1 m; HEC-6 1 ft or 10 % of depth); HEC-RAS finds multiple energy minima over wide flat
  overbanks and only warns; Courlis uses psi = 1; MASCARET Debord ramp. My controls
  (controls_psi1_debord.out): psi = 1 and Debord do NOT cure (flips at 200 steps); section only smooth
  one (0 flips at 200, 1 at one step). Decision for AW stands: "section" as divided default after 3 fixes.
  LITERATURE AGENTS OUT (AW: read HEC-RAS and other manuals/code on the leapfrog pattern): Opus
  a77f72582fdd900ce (HEC-RAS, HEC-6, MASCARET/Courlis), Sonnet ae11947b597ae2b57 (Delft3D source, BASEMENT,
  TELEMAC, 1D morphodynamic numerics papers); output docs/analysis-bed-odd-even/literature/ (uncommitted
  until they report). AW asked whether time accuracy is part of it: yes (one step vs 200 steps differ
  0.14-0.37 m), but not all (exact and two-flow modal alternate even at 200 steps on short fills).
  ROUND 4 MERGED. RECOMMENDATION (agent's) FOR AW: divided channel with `_fit_length = "section"` for overbank
  morphodynamics (only method smooth at 200 steps in every case; identical to "exact" in bank), after three
  fixes: floor re-derived for it (least n 0.089 < 0.1), a gravel Jacobian bite moved in bank, the half-meter
  light-Y test re-pinned. 36-case table: 99 of 108 identical; overbank backwater far errors +15-40 %;
  F_valley_narrows better. Two-flow `_modal_rows` not proposed (junction reach amplifies +1.35). No method
  makes one long step match: keep steps short across the bank top.
  BED ODD-EVEN ROUND 3 MERGED (`_cut_at_bank_top` private, off: closer to the 200-step answer where it
  completes, but chatters under "exact" (49,813 parts) and half the cases hit max_parts). KEY: step-converged
  answers on short fills are smooth only under "section"; "exact" and two-flow modal alternate even
  converged. Round 4 out (same agent): two-flow analog of "section"; full effect of "section" as the divided
  default. AW decides the method.
  WIDTH SPEED MERGED (bitwise unchanged; long tier 247 -> 163-168 s; light Y two-flow run 164 -> 78 s; default
  tier 1114 passed, long 41). Next cost: failed Newton solves (66 % of evaluations in one case).
  BED ODD-EVEN ROUND 2 (docs merged): two flows have their own false control at sigma held (dl_c/dh -0.78
  to -5.2 at 2.5-5 cm over banks); the one-step pattern = long backward-Euler parts across the bank top
  under every method (head traps supply, node below cut); 200 steps smooth; "section" NOT general; four
  prototypes failed. Agent resumed to build: cut parts at the forecast bank-top crossing.
  BED ODD-EVEN MERGED (default tier 1112): cause = divided section's false control just over the bank top
  (dE/dh -0.11 at 1 cm; A -0.47 to -0.99; channel load falls 30x in 5 cm); in bank the scheme damps the
  mode as the linear model says; face weighting and exchange ruled out. Fix `_fit_length = "section"`
  (private): divided Y one step 0.236/-0.056/0.241/-0.058/0.384 -> smooth wedge. Open: two flows modal
  still alternates on the Y; lone fill as one 0.2-yr step. Relief does NOT cure it (relief_cure.out;
  fewer parts). FOR AW: "section" as the divided default (changes results only over the banks).
  AW 2026-12-08: "Generate the diagnostics and come up with the solution as best you can." + "Try to work
  autonomously." BED ODD-EVEN (the light-Y alternation is in the BED, also under the divided method,
  cleanest with fit 10/3): agent ae1208e96a851b078, ~/models/FluvTree-bed-oddeven, analysis/bed-odd-even.
  WIDTH-ROOT SPEED (76 % of evolve time; results identical to rounding): agent aaa5afe041636eabc,
  ~/models/FluvTree-width-speed, feature/width-root-speed. Conservation test tightened (3939466, bites).
  TEST TIERS MERGED: `python tests/run_tests.py` = default tier, 1099 tests in 72 s (8 workers; was ~245-500 s
  for all); `long` = 40 rare runs; `--all` both. Runner sets one BLAS thread per worker. Agent's findings
  for AW: (1) the light-Y evolve test barely tests alternation (share ~0 at nodes 5-8 at 3 yr; after one
  0.1-yr step the share alternates 0.84, 0, 0.34, 0.26); (2) the tributary-off conservation test cannot
  see a 1e-5 flux error (tol 0.6 m3 vs ~0.05); (3) two 0.5-yr steps after a discharge doubling 37 s.
  TEST TIERS OUT (AW: "Do not run on all cores. Make the tests unit test like if possible. You can have
  longer tests that are rarely run."): agent a475a366638f3c72a, ~/models/FluvTree-test-tiers, branch
  feature/test-tiers; default tier unit-like, `long` marker tier for rare runs; never above 8 workers;
  tests and runner only. The faster width root (B) not yet asked.
  AW 2026-12-08 (German, on depressions): levees noted, but floodplain channels nearly always connect the
  river to ground far from it, so water can reach anywhere; one exponential with a position parameter
  can stand for practically everything: a parameterization with little information that still says
  where on the floodplain things happen. So: no fourth parameter (connecting channel) needed; shape and
  p stay. Default p = 0 (AW 2026-12-08: nearest depressions reached first, the swale behind an overtopped
  levee; then crevasse splays and chutes carry water outward; practical and numerically stable).
  EXCHANGE WITH RELIEF MERGED (suite 1109 passed, 324 s at -j 14): `_floodplain_shape` "even"/"exponential",
  `_depression_position` p (default 0 proposed; AW to decide); relief 0.1-0.2 m: fitted/split weights
  converge 187-193 of ~210 without continuation (82 at relief 0); issue #2 one solution from all four
  starts at relief >= 0.05 m (not a proof); constant weight's circulation persists. TEST SPEED
  (2026-12-08, mine): one test 459 s sets the floor (depth-weight light Y 3 yr); 14 tests > 60 s = 52 %;
  76 % of an evolve test's time is the width root (~49 section evaluations per call); proposals A1
  shorten that test (AW), A2 16 workers + longest first (~196 s simulated), B faster width root.
  EXCHANGE WITH RELIEF OUT (agent aebb54f4cd3ca401b, ~/models/FluvTree-exchange-relief, from 01bd858):
  AW: floodplains flood first in depressions (deeper, smaller area, no thin film); "parameterize the
  floodplain"; "your tapering ... with shallower flows" = the floor taper's exponential CDF for the
  floodplain, wetted fraction 1 - exp(-y/H); AW: "The exp taper should, I hope, work well." Shapes:
  uniform (relief) and exponential (taper), plus the depressions' lateral position.
  EXCHANGE COST MERGED (exchange_cost="dissipative", off; suite 1080 passed). Route drag clears most
  circulation roots but direct solves converge 96/278; continuation in the cost's strength reaches a clean
  root in all 20 fitted-weight cases; removes no structural special case; uniform stage-discharge
  unchanged (needs interface shear). QUESTIONS TO AW: build continuation into the solve; narrower active
  width at film onset; two-water-surface exchange law; interface shear.
  EXCHANGE COST OUT (AW: "Try your idea ... full drag along the integrated route ... Lateral motion
  always costs energy without gaining any ... a more generalizable way ... so we don't need special
  cases"): agent ac36be086eaeefdb4, ~/models/FluvTree-exchange-cost, branch feature/exchange-cost from
  493d785; notes docs/analysis-exchange-cost/NOTES.md. Strictly dissipative exchange in every two-flow
  reach (momentum of crossing water, lateral-route friction; interface shear optional), and a general
  form that may retire the head split condition, outlet channel-only row and junction special rows.
  MERGED 2026-12-08: wall caps folded onto the width rule (both solvers; NonFiniteBedError); floor
  re-derived for the corrected length, which IS NOW THE DEFAULT (`_fit_length = "exact"`; one line to
  revert). Suite 1057 passed. Trade-off (agent's 36 cases, floor 0.1, fit 10/3): all converge under
  both; floored nodes at 10 m 27,995 -> 13,599; worst node 0.595 -> 0.492; far max 1000 m 0.033 ->
  0.044, 10 m 0.0109 -> 0.0157 (near-critical outlet: backwater decays over ~20 m vs linear 1.37 m);
  6 cases worse, 5 better. Test bounds moved: L_Fr0.95_high 0.012 -> 0.016; floor tests to 5-m cells.
  OPTION B (floodplain row ends on the level) BUILT BEHIND A SWITCH, OFF, NOT MERGED (code on
  feature/floodplain-row-at-level; notes merged 2b63cd3): it does not remove the spurious roots (phi > 1
  roots 48 -> 38, water surface below level 31 -> 9, converged 220/240 -> 169/278; 0 of 28 at the level
  junction +0.5 m); issue #2 still two solutions. Literal B ill posed. QUESTION TO AW: next candidate
  F (exchange between parts costs energy) or a split bounded by construction 0 <= Q_f <= Q.
  DIFFUSION DECISIONS MERGED (bce11aa; suite 1035 passed, 1 xfail): BDF2 restart above step ratio
  1 + sqrt(2), DiffusionSolver.step_weights read-only, gravel width-mode tests. Wall-cap fold: the two
  rules differ only with hydraulic_radius=True (capped mode takes the larger flux = wider than the
  valley); agent resumed to fold onto the WIDTH rule (AW: "the widest the channel can be") and to make
  the gravel-valley-below-threshold NaN a clear error.
  2026-12-08 AW ANSWERS: 1 b (re-derive floor for the exact length, then default: agent a460eb73d5a60eee0,
  ~/models/FluvTree-floor-exact); 2 relief in meters, public: DONE 384a7e0 (floodplain_relief=);
  3 fold the wall caps ("the widest the channel can be") + BDF2 restart + read-only step weights +
  gravel width-mode test: agent acb5ccf1ff3858673, ~/models/FluvTree-diffusion-tidy; 4 critical-flow
  cap "Perhaps. How steep ... detached jet?": answered in chat (6.26 % face, 42 m over 0.7 km in
  alluvium, Fr 2.2-2.8, critical depth 3.0 m: a steep chute, not a jet; recommendation no cap);
  5 B (floodplain row ends on the level): agent a103ce63cb734030e, ~/models/FluvTree-mouth-row.
  2026-12-08: ISSUE #2 opened (double solution, left ambiguous by AW). CREEK BACKFLOW (phi > 1 at the
  last node above a water level) = SPURIOUS ROOT (docs/analysis-creek-backflow/NOTES.md): rows hold,
  roots not unique, water surface below the level it drains to; on 17e5ab0 the default fitted/modal
  weights land on phi 0.83; still reachable with fit None and on a lone creek. Cause: that node's
  floodplain has no row ending on the level. Proposals A (close by divided split; moves good root
  0.833 -> 0.915), B (floodplain row ends on the level), C, D (phi bound: fails), E, F. FOR AW.
  DECISION 5 TRIAL (2026-12-08, mine): exact as default -> 33 failures in the affected files (floor
  with fit 26, references near/above critical 5, bookkeeping 2); reverted; question to AW: (a) only
  without floor, (b) re-derive floor first (recommended), (c) leave off. Decided by me as obvious (AW
  allowed): accept the level junction's two choices and split weight with level; keep auto
  iteration; build BDF2 restart at ratio > 1+sqrt(2); expose step weights read-only; keep the old loop
  private; gravel in width modes allowed + add a test; keep width-mode process defaults and the head
  face's law; keep 50 passes and faces' weight; rerun F_jump and bankfull start with today's code.
  OPEN QUESTIONS TO AW: decision 5 / floor; relief units and public; which wall cap; critical-flow cap;
  creek-mouth fix A or B.
  DEPTH WEIGHT MERGED on the main line (suite 1027 passed): modal weight works with level junction,
  scaled, relief; refused with the floor per part (and with decision 5's length); split weight with
  the level junction now ALLOWED (changed refusal test; AW to confirm). ALL AGENTS IN; none out.
  DEPTH-WEIGHT BUILD COMPLETE (feature/depth-weight-two-flow, 5 steps + decision 5 OFF by default:
  switching it on moves 16 tests, and at Fr >= 1 the agent's guard (weight 1) stops the floor acting;
  `_fit_length = "exact"` turns it on). Light Y at +0.5 m now evolves; double solution pinned
  (over banks 1.0455 cm from the solver's start, 5.06 mm in bank from the divided start). Merge into
  8ad8417 conflicts (8 hunks); aborted; agent resumed to merge the main line into its branch.
  FOR AW: decision 5 default; the double solution; agent's choices (lam_h x (10/3)/kappa; 50 passes;
  channel's Froude over banks; weight 1 at Fr >= 1; faces keep the divided fitted weight in evolve).
  ALL DIFFUSION WORK ON THE MAIN LINE: feature/valley-wall-merge merged into feature/dynamic-width
  (01e3841; suite 956 passed). The frozen ~/models/FluvTree branch's content is now all here.
  NEWTON FLOOR MERGED on valley-wall-merge (1191926; agent's numbers: Moose Lake-Kettle 60 x 10 yr,
  newton -18.700 -> -0.000 m, auto 0 unconverged / -0.001 m; the -18.7 m under auto was before the BDF2
  fix; St. Croix onset 156 s -> 14 s, no unconverged step). Valley suite before it 816 passed; after it
  running. FLOOR PER PART MERGED into dynamic-width (main line), suite running.
  PICARD FIX BUILT (feature/picard-junction; Newton on the face equations, evolve(iteration="auto")
  default = Picard then Newton on a failed step (agent's proposal); Moose Lake-Kettle 60 x 10 yr:
  24 unconverged steps under Picard -> 0, lowest bed vs floor -421 m -> -18.7 m; suite 813 passed).
  BOTH MERGED on feature/valley-wall-merge (225ab78 bdf2, c5f57b8 picard); suite run started. GAP: Newton
  does not apply the floor fallback (the -18.7 m); Picard agent resumed on feature/newton-floor from
  c5f57b8. FOR AW: iteration="auto" default; a critical-flow cap (physics).
  BDF2 FIX BUILT (feature/bdf2-bounds from c5c0bce, ~/models/FluvTree-bdf2-build; 24c5b87 fix,
  3f28db1, 384a921 tests, 1b5e1d1 docs; suite 811 passed; undershoot -1.3253 m -> -1.5e-11 m; defaults
  hash-identical in 10 cases; agent's numbers). Merge into valley-wall-merge after the Picard fix.
  Note: on the merged line a source_rate changing between steps restarts BDF2 as Euler.
  BDF2 PHASE 1 IN (analysis/bdf2, ~/models/FluvTree-bdf2, 2ef4487; agent's numbers): undershoot = the
  history term moving a node after its outflow shuts off (-1.33 m in a small case); the 1.1e-3 budget gap
  = BDF2 (2nd order) against a 1st-order flux sum, not lost sediment. Prototype 079fe5f: backward Euler
  only at nodes BDF2 leaves below the floor; bound holds at convergence, budget 1.2e-12, defaults
  byte-identical. FOR AW: the fix; Euler restart at a step ratio > 1 + sqrt(2); expose per-node time
  weights. Citation Bolley and Crouzeix (1978) unverified. Phase 2 waits on the merge commit.
  a287743d48bb869bf two
  flows with junction="level" and the scaled form (~/models/FluvTree-two-flow-level). All three edit
  src/fluvtree/solvers/evolving_channel.py.
- WAITING ON AW: (1) relief: shape, size (meters or fraction of bank height), make public;
  (2) the bankfull start's options after the depth weight; (3) the F_jump floor-anchor case;
  (4) the Mississippi session's work: AW: "much of that work may be performed in parallel"; asked
  whether to do it in our branch or another (answer given: a new branch from ours, an agent merges
  feature/valley-wall-width into it and works the diffusion-solver items 1 face vectorization,
  3 Picard at a hanging junction, 4 BDF2 bound and budget; items 2 floor H and 6 backwater in the
  diffusion solver are AW's decisions). Not yet started.
- MORPHODYNAMICS, NEXT PHASE (recorded, not to be worked now): the creek head fills under a raised base
  level (docs/analysis-two-flow-stall/NOTES.md); the three-level design note
  (docs/analysis-aggradation-observations/DESIGN-threads-and-exchange.md, AW's answers at its end);
  relief's history (docs/analysis-floodplain-relief/HISTORY.md: relief stalls a filling channel at a
  bank near s/2).
- KEEP: the finding AW asked to keep (memory note margin-diffusion-equals-threshold).
- The entries below are the running record, newest first after this section.

# FRAME: where the FluvTree width, backwater and evolving-channel work stands

Written 2026-11-27 before a context compaction. Read this first, then verify every structural fact below with git
before acting. Roles and next actions, not a results log.

## State at the end of 2026-12-03 (read this first; the sections below are older)

**AW changed course on 2026-12-03: simple models first, benchmarked against outside models, then back to the
morphodynamics.** The plan and its progress are `PLAN-simple-models-and-width-bridge.md`; read it next.

- **Defaults of the dynamic solver, since be9eb8a (AW: "we really need to update what our defaults are"):**
  the standard step for the energy equation (`_energy_form = "step"`), the transport law applied at the face to
  what three cells carry there (`_face_rule = "law"`, `_face_kappa = 0`, widths by the bounded ratio). The
  centered energy slope and the face sections, which the older sections below call the default, are options.
  The centered form stalled the sand backwater at 10 yr with fixed and dynamic width alike.
- **Cost of the new defaults, measured (diagnosed in the bullet on the outside codes below):** on the gravel fill case the threshold-type laws
  (tapered Wong and Parker, Parker 1990, sharp Wong and Parker) have more failed solves than under the old
  defaults (36 and 31 against 9 and 8 for the first two, same 200-s budget); Wilcock and Crowe, AW's choice for
  the dynamic model, runs 258 yr with 12. Outputs: `analysis-energy-forms/default_switch/`.
- **The standard step is a method for subcritical flow, and the solver now says so (5e980c9).** `evolve`
  warns once per call where any cell is supercritical (specific energy falling as depth rises;
  `last_supercritical`), and `_march` raises where no part converges and the flow is supercritical. Measured
  at fixed width (`analysis-fixed-width/supercritical_flow_output.txt`): equilibrium holds at Froude 0.68 to
  1.37; an incising bed is followed at Froude 1.08 (2.2595 m against the normal-flow solver's 2.2448 m) and
  the run crawls at 1.37; no unconverged solve accepted. Not tested: a supercritical reach under an imposed
  downstream level (no hydraulic jump is placed). Side finding, not looked into: at fixed width a raised
  supply stalls in year 1 at steps of 1 yr at every slope (the head channel fills; a held channel is not
  erased).
- **What D-Flow FM, SOBEK-RE and HEC-RAS do, and what it gave us:** readings in `analysis-outside-solvers/`
  (three agent reports, nothing run); the devices tried on the gravel fill case in
  `analysis-outside-lessons/README.md`. None lowers the failed solves under both transport laws without a
  cost in accuracy (close-and-solve-again, pseudo-time and damped steps, friction weight, donor-cell face,
  shorter steps, finer cells). Taking the velocity head away does (36 to 7, 12 to 4). WHY is not known: near-critical flow over a floor
  without a channel was my first reading and did not survive (`analysis-partial-inertia/README.md`: fading
  the velocity head towards critical flow, a fraction of it, no alpha, a lagged width: none lowers them).
  AW (2026-12-03): stay with the coupled implicit solve; MASCARET for validation, also of transcritical
  states; think through transcritical flow in the implicit solve. The trial options are a patch in that directory,
  not in the solver. SOBEK-RE's solver inside D-Flow FM as a benchmark: `analysis-sobek-implicit1d/`.
- **Flow through critical flow and on cells that do not resolve the backwater (plan T in the plan file; AW,
  2026-12-03: no remeshing; "attempt this full implementation").** Two trial options in the solver, OFF by
  default, with 9 tests (`tests/test_mixed_regime_flow.py`) and the record `analysis-partial-inertia/README.md`:
  - `_inertia_fade = (m, F_T)`: the velocity head fades to zero at Froude F_T (local partial inertia; source
    and exact form in `NOTE-velocity-head-fade.md`). It makes the flow solve converge through critical flow.
    Use (10, 1): the HEC-RAS pair (4, 0.8) moves subcritical answers.
  - `_friction_fit = kappa` (10/3): the friction weight of the standard step fitted to reach length over
    backwater length, psi(r) = 1/(1 - exp(-r)) - 1/r, r = kappa L mean(S/h), inside Newton; AND the face rule
    "law" reaches to its neighbors by 2 (1 - psi) (`_face_fit`). The two belong together: with psi = 1 a node's
    depth is the normal depth of the reach below it, so its section is the face's; a symmetric face then puts
    the bed half a cell out of place (gap to the base model 0.97 m against 0.012 m).
  - Measured with both: fixed beds on 1,000-m nodes, depth error 0.034 (break) and 0.004 (jump) against 9.6
    and 0.64; fixed-width gravel incision at Froude 1.37 runs (it stalled) and follows normal flow to 0.3 %;
    sand backwater unchanged to 0.0001 m; gap to the base model 0.0200 / 0.0254 m (defaults 0.0259 / 0.0326).
  - NOT adopted: a critical-depth control at a break (it destroys normal flow in steep reaches on fine cells).
  - OPEN, and the reason the defaults are not switched: on the gravel fill case the fitted weight is about 2.5
    times farther from the refined answer at the head than the defaults (a mound narrower than a cell, with a
    scour below it that the fitted weight deepens), and the failed solves are not fewer (24 to 26 against 36;
    12 to 13 against 12). Fixed width with supply x 2 at Xi 0.1 still stops: the head's banks fall to zero in
    0.09 yr and a held channel is not erased (AW's question to decide: what a held channel does when it fills).
  - MASCARET's transcritical kernel on the three fixed beds: `analysis-mascaret-transcritical/` (an agent's
    record; `compare.py` rerun by the main session to its stored output). It confirms the REFERENCE that the
    options were measured against (`tests/golden/mixed_regime_reference.npz`): relative depth difference
    1.1e-05 to 1.9e-05 more than 500 m from the break or jump on the uniform and jump beds, and 1.1e-05 to
    6.1e-03 on the break (2 to 50 m sections), where MASCARET does not settle (kicks of 1e-6 to 1e-3 m).
    MASCARET has g = 9.81 compiled in; the reference uses 9.805.
  - RUNNING THE TESTS: `python tests/run_tests.py [subset ...]` (`--list` shows the subsets). `transcritical`
    takes 8 s, `quick` 20 s, everything 90 s (363 tests; it took 3 to 4 minutes before).
  - AW (2026-12-03): "Let's finish making a fully working model for a stable bed and banks"; the evolving
    channel comes after. THE FIXED-CHANNEL SUITE: `tests/mixed_regime_cases.py` (36 cases across Froude number
    and geometry, with a mixed-regime reference for each), `tests/test_fixed_channel_flow.py` (111 tests),
    scorecard and record in `analysis-fixed-channel/` (README.md). Run: `python tests/run_tests.py
    fixed-channel` (14 s). With both options (and `_outlet_fit = True`, the reach to base level as a reach like
    the others) all 108 flow solves reach one answer, 36 / 36 / 35 of 36 within 0.05 away from the changes on
    1,000 / 100 / 10 m nodes; under the defaults 23 / 20 / 16. One known miss: a backwater at Froude 0.95 on
    10-m nodes, 0.083, the cost of the fading (m 10, F_T 1; sharper fading loses solves).
  - WHERE THE FADING IS NEEDED IS DERIVED (`NOTE-velocity-head-fade.md`, last section; AW asked for it): with
    the fitted weight a departure of the depth is damped from node to node where Fr^2 < (r/2) coth(r/2),
    r = kappa L S / h (cell length over backwater length). Predicted against the scorecard: 21 of 21.
    `_fade_fit = "limit"` (trial, off) ends the fading at that limit: every solve still converges and the
    fading costs nothing on long cells (gap 0.0121 m, as with no fading). `_fade_fit = <number>` is the
    earlier, tuned form of the same idea; the derived one replaces it unless AW says otherwise.
    In LaTeX at AW's request (2026-12-04): `note-stability-limit/stability-limit.tex` and `.pdf`.
  - THE ONE MISS IS NOT A FAILED SOLVE (2026-12-04, `analysis-fixed-channel/near_critical_miss.py`): the
    Froude-0.95 backwater on 10-m nodes converges in every form. Its backwater is two cells long; the fading
    (10, 1) keeps 0.40 of the velocity head at Froude 0.95, makes dE/dh 4.69 where it is 0.0975, and the
    depth at the third node is 0.040 m too great, with a tail over the next nodes. The limit cannot help: it
    says where the fading must end, and the error comes from the ramp below it.
  - THE RAMP IS REBUILT ON THE CONDITION (2026-12-04, AW: "move on to adjusting the ramp"):
    `_fade_fit = ("floor", mu)`, trial, off. Below the greatest depth h* at which
    n = dE/dh + (psi - 1/2) L s falls to mu, E is continued with n = mu; above it E is untouched. mu 0.1
    (proposal): 108 of 108 solves reach one answer; Froude-0.95 backwater on 10-m nodes 0.0109, as with no
    fading; largest far error 0.0331 / 0.0249 / 0.0109. Record with the two shapes that failed first:
    `analysis-fixed-channel/README.md`, last section.
  - **THE FLOOR IS THE FADING (AW, 2026-12-04: "keep the floor and remove the other 2, with mu equals 0.1.
    That sounds pretty good to me").** The option is `_energy_floor = mu` (off by default; tests use 0.1).
    `_inertia_fade` and every form of `_fade_fit` are REMOVED from the solver (last commit with them:
    a308133); the bullets above that name them are history. The fixed-channel suite and the mixed-regime
    tests (its two mobile-bed tests among them) run on the floor and pass: 480 of 480, no expected failure.
    Without the fitted weight the floor takes psi = 1/2 (n = dE/dh). Scorecard: `MU=0.1 ... scorecard.py`,
    output `analysis-fixed-channel/floor_scorecard_output.txt`.
  - Two ranges of depth with n < mu (a channel with a floodplain: below critical depth in bank, and just
    above the banks). An agent's search found the floor of the upper range alone failing there
    (`analysis-two-bands/REPORT.md`; reproduced by me). FIXED 2026-12-04: the floor is E - D,
    D(h) = integral above h of max(mu - n, 0), any number of ranges, bank height a bound of the quadrature,
    the base-level energy lowered by the outlet node's D (`_floor_table`, `_floor_drop`). After the fix:
    `analysis-two-bands/after_fix.py`; three tests that fail on the old floor. Open inside it: where the
    section changes along the reach under a flow between the two ranges, D does not cancel (unmeasured).
  - **PUBLIC FLOW-ONLY METHOD (AW, 2026-12-04: "Please build the public flow only method"):**
    `EvolvingChannelSolver.solve_flow(tol, max_iter, stability_floor=0.1, friction_fit=10/3, store=True)`:
    the steady flow on the held bed, banks and widths, with the floor and the fitted weight on for this
    solve alone (`evolve` is untouched); returns depth, water surface, velocity, friction slope, energy
    head, Froude number, and flags (overbank, supercritical, floored); raises where Newton does not
    converge. Tests: `tests/test_solve_flow.py`. No YAML input exists in FluvTree yet. AW (2026-12-04):
    his other models have YAML input files (gFlex; "Hydro Ravens", since renamed) and a YAML file feeding
    CSDMS/BMI-compliant code "should be straightforward, especially with these examples". Not started;
    shape it after the BMI audit (BMI's initialize takes a configuration file).
  - Floodplain forms (AW, 2026-12-04: rough floodplain and Debord now, NO RELIEF for now, "this caused
    errors"): all four combinations pass on the seven over-bank cases (`analysis-fixed-channel/
    floodplain_forms_output.txt`; tests in `test_fixed_channel_flow.py`).
  - Agents out on 2026-12-04 (measure and diagnose only; their numbers are UNVERIFIED until recomputed):
    the two-band frontier (`analysis-two-bands/`), a confluence suite across regimes
    (`analysis-confluence-flow/`), and an audit of CSDMS/BMI/Landlab compatibility (report in the session
    scratchpad, `bmi-audit/REPORT.md`). AW on the first: "If and when you find it, you know what to do."
  - CONFLUENCE SUITE (agent, 2026-12-04; `analysis-confluence-flow/REPORT.md`; its matrix numbers are the
    agent's, I reran only its three minimal scripts): Y network, 64 regime combinations x 2 discharge ratios
    x 3 spacings. With floor + fit all 384 runs reach one answer within the single-reach far tolerances.
    The solver's junction is an ENERGY step from each tributary's last node to the trunk's first node, and
    the trunk's first node always sits on its own reach's depth. Three junction errors follow, all within
    100 m of the junction and only at unequal unit discharge: (F1) the gap's friction partly from the
    trunk's section ponds a tributary above a steep trunk; (F2) a supercritical arrival cannot set the
    trunk; (F3) a tributary of high unit discharge chokes at the junction under the energy rule. Stage and
    momentum rules differ from energy by tens of percent near the junction. No fix made; the junction rule
    is AW's decision.
  - AUDIT of CSDMS/BMI/Landlab (agent, 2026-12-04; scratchpad `bmi-audit/REPORT.md`, summary in the session):
    no written BMI intent for FluvTree (BMI is in the TerraPIN coupling note); the written contract is
    read-fields/write-fields processes without state (`fluvtree-engine-architecture.md`), which
    `EvolvingChannelSolver` does not honor (state on the solver, no Process, private switches).
  - INTERFACE (AW, 2026-12-04): "ideally ... something that looks like my coding style, and then have
    something that is CSDMS/BMI compliant. If this is too great a leap, at very least ... our prior method
    for managing inputs and outputs", which he then named: "the read field, write field contract".
    Checked the same day: his style is in SRLP (`~/models/SRLP/srlp/srlp.py`), pre-AI GRLP (dd3b923) and
    `~/models/model-template` (README says where each convention came from): one class, `__init__()` with
    no arguments listing every state attribute with units, one `set_*` per input, `compute_*` for derived
    quantities, `initialize / update / run / finalize`, state read off attributes. gFlex adds a YAML file in
    sections (mode, parameter, input, output, numerical) and `gflex/bmi.py`, a BMI v2 wrapper whose
    `initialize(config_file)` reads it. FluvTree's ports (2026-07-29 on) were NOT in that style from the
    start: constructor keywords, Process classes, fields on the network. Proposed order, not started:
    (1) field contract in EvolvingChannelSolver + a Process; (2) a front class in his style over the
    network; (3) YAML as gFlex; (4) BMI wrapper as gFlex.
  - CONCLUDED TRIAL PATHS REMOVED from `EvolvingChannelSolver` (AW, 2026-12-04: "Indeed, remove. The
    concluded trial paths."), one commit each, 557 of 557 tests after: `_bound_smoothing`,
    `_narrowing_fade_power`, `_narrowing_explicit`, `_width_substeps`, `_velocity_head_factor`,
    `_switch_between_steps = False` with `_advance`, the energy form "blend" (`_energy_blend`),
    `_friction_weight_head`, `_allow_rising_energy`, `_face_plain_beside_closed`, `_face_limiter`
    (van Albada, bounded). None was set by any test. Last commit with them: 6adb992; analysis scripts under
    `docs/` that set them are records and run there (set on a newer solver they do nothing, silently).
    LEFT, because tests set them (mostly to show that a test bites against the older way):
    `_width_relaxed = False` with `_width_root`, `_exchange_relaxed = False`, `_flow_after_edit = False`,
    `_energy_form = "centered"`, `_face_rule` "section" | "centers" | "upwind2" with `_face_upwind`,
    `_face_kappa`, `_face_log`, `_face_ratio`, `_refuse_negative_loads = False`, `_face_fit = False`.
    Their removal takes those halves of the tests with it; proposed for the pass that puts the solver
    under the field contract. Live options, not trials: `_energy_floor`, `_friction_fit`, `_outlet_fit`,
    `_floodplain_relief` (parked by AW), `channel_blend`.
  - **STATE ON THE NETWORK (AW, 2026-12-04: "Having the state held together is essential because then any
    process module can act on it. And nothing is hidden inside a process module ... ensure that all of the
    code follows it").** Done for the evolving channel: `z_f`, `z_t`, `b`, `h`, `_closed`, `_cut` of
    `EvolvingChannelSolver` are properties over the segment fields `z`, `thalweg`, `b`, `h`, `no_channel`,
    `cut_without_channel` (arrays read from them are read-only: assign whole arrays); the state is written
    at construction and read before every step (`_take_state`; a held width is `b_engineered` as it
    stands); where another process changed it, the solver drops what it remembered of its last step
    (`_part`, `_fill_rate`, `_net_accepted`); `resume=True` takes up a run from the network; the flow
    options are constructor arguments (`stability_floor`, `friction_fit`); `solve_flow` writes its results
    as fields; `fluvtree.EvolvingChannel` is the process (front door). Tests:
    `tests/test_state_on_the_network.py` (564 of 564 in all). STILL OFF THE NETWORK, in every solver, not
    changed (it would move golden results or is the framework's stated rule): the BDF2 history `_zold2` of
    the finite-volume and diffusion solvers (a change by another process between steps enters it as bed
    velocity), and `Q`, `B`, `x` read once at binding (`solvers/base.py`: "Constant-in-time reach state";
    re-binding the process is the way to change them). The test-only switches (see above) are still
    private attributes. Found on the way: a held gravel channel WIDENED by 2 % from its threshold width
    stalls the next step (the bed goes immobile); narrowed, it runs.
  - JUNCTION LITERATURE (agent, 2026-12-04, `analysis-junction-literature/REPORT.md`; its claims are the
    agent's): equal water level at the junction point with each tributary marched up from it is what
    MASCARET's steady kernel, MIKE 11, D-Flow FM 1D, SWMM and Flood Modeller do; flume errors of equal
    stage 10 to 20 % at downstream Froude 0.5 to 0.7, small below about 0.35 (Kesserwani 2008, not read);
    the energy rule can have no solution; only HEC-RAS steady covers a transcritical network marched from
    downstream (specific force for supercritical arrivals). AW leans to equal water level; not built.
  - OUTLET CELL OF THE BED (agent, 2026-12-04, `analysis-outlet-cell/REPORT.md`): no code read fixes the bed
    one reach below the last cell; SOBEK-RE alone is better than first order (extrapolated flux, free bed
    on a half cell). Recommended: the face below the outlet node from two sections, the node's and one at
    base level, as an interior face (second order in a stand-in problem). AW: "If anyone has a good
    solution, I'd like to implement it". Not built.
  - **QUEUE OF 2026-12-04, DONE while AW was away** (he asked: the base level updates right after the
    junction agent, unless something blocks). 582 of 582 tests at tip 9701656.
    - JUNCTION `junction="level"` (agent; commits 0cad8b7, 6abbe5f, 19fa62e; reviewed, suite rerun by me;
      its numbers are the agent's): an option of `EvolvingChannelSolver`, default "energy" unchanged
      (2304 of 2304 rows of the confluence matrix identical). Each tributary's last reach ends on its own
      section at the trunk's water surface and thalweg. Against the stage-rule reference: F1 (ponded
      tributary) gone, F3 (choke) gone, F2 (supercritical arrival cannot set the trunk) unchanged. Two
      problems it found, NOT fixed: where the trunk is shallower than the tributary's critical depth the
      section below is supercritical and drowns the tributary's end (suggested: take it at no less than
      its critical depth); on 10-m nodes with a mobile bed the unchanged sediment face below a slow
      tributary gets a negative slope. `analysis-junction-level/NOTES.md`.
    - BASE LEVEL FROM THE NETWORK (mine): all three solvers read `x_bl`, `z_bl` before every step
      (`LongProfileSolver._read_base_level`); where `x_bl` moved the faces are rebuilt
      (`_build_faces`; the backwater's `bind_geometry`). The water surface at base level is the
      outlet-node field `water_surface_bl` (an elevation or "normal"), read at every solve by the
      evolving channel and by `GraduallyVariedFlow`; their `water_level` argument writes it; NO DEFAULT:
      where neither gives it they raise (the evolving channel used to take normal flow silently, the
      backwater warned). `build_network(..., water_surface_bl=...)`. Tests' builders state normal flow.
      Analysis scripts under `docs/` that build a solver with no water level now raise: records.
    - JACOBIAN at a water level given at base level: the outlet's energy row lacked its dependence on
      the outlet node's bank height (the thalweg at base level lies one bank height below `z_bl`); miss
      2e-5 -> 3e-6, and 8e-4 -> 3e-6 with `_outlet_fit`.
    - OUTLET FACE with base level as the cell below (`_base_level_section`; acts only with the fitted
      weight, `_outlet_fit` and a given water level): BUILT, Jacobian exact (1.6e-10 in the outlet's
      sediment rows), and MEASURED NOT BETTER (`analysis-outlet-cell/outlet_face_check_output.txt`,
      sand backwater, 500 yr, cells 4, 2, 1, 0.5 km; rise of the bed at 196 km, 4 km above the outlet):
      outlet left as it was (`_outlet_fit` off) 2.7960 2.7958 2.7955 2.7953; `_outlet_fit` with the
      node's own face 2.4541 2.6810 2.7381 2.7667; with base level as the cell below 3.1456 2.9882
      2.8890 2.8443. HYPOTHESIS (not tested): a bed fixed at base level under standing water is a sink
      with a step in the bed (a delta front); the river just above it keeps its own section, so a
      section at base level, deep and slow, is not what the last reach runs into, in the flow
      (`_outlet_fit`) or in the face. On a FIXED bed, where the bed is prescribed down to base level,
      `_outlet_fit` is right (the fixed-channel suite). For AW: on a mobile bed leave `_outlet_fit` off
      (nothing to build), and decide whether the face stays in the code.
    - ENERGY REFUSAL REMOVED (AW, 2026-12-05: "Let us abandon the energy rule overall. A refusal rule can
      be a good diagnostic but is usually bad in a model: nature likes to bend rules."): `_system` no
      longer returns no residual where the energy line rises across a face. Measured before and after
      (`analysis-energy-refusal/`): it fired in 2 to 4 of 128 to 846 calls of `_system` in three
      mobile-bed runs; results differ by at most 9e-11 m (bed) and 2e-9 m (width). The other refusal (a
      negative sediment load at a face, `_refuse_negative_loads`) and the old face rule that needed it
      ("upwind2", with `_face_log`) are removed too (AW: "Yes and yes. Streamlining is good"): the
      default rule "law" carries ratios and cannot give a negative load. 579 tests pass (three tests
      of the old rule went; five now read the rule "law").
    - AGREED WITH AW (2026-12-05), not built: ONE "section below" for every node, used by its flow
      equation and by its sediment face (along a reach the next node's; at a tributary's end the
      tributary's own channel and discharge under the trunk's water surface; at the outlet what base
      level supplies), and the level below felt by Froude number, fading smoothly to the section's
      critical depth as Froude nears one (no hard switch; derive the fade and show AW first). Energy
      HEAD (per unit weight) is what the flow equation holds; at a junction the weaker stream's head
      rises. Caution: on a mobile bed the outlet's own section was the best "section below" at base
      level (delta front); measure the same at a junction before assuming.
    - FROUDE FADE, derived and plotted for AW (2026-12-05; `analysis-froude-fade/fade.py`, `fade.png`):
      the energy head that a level offered from below imposes on the section at a reach's lower end is
      E(h_L) on the subcritical branch and E(h_c) below it, so its sensitivity to the level is
      max(1 - Fr^2, 0): continuous in value and slope, a step only in curvature (3/h_c to 0). General
      form: E - integral above h_L of max(-dE/dh, 0), the floor on dE/dh alone at zero margin (no
      friction term: a boundary section has no reach below it). Optional smoothing over the band
      |1 - Fr^2| < delta, exact outside it: w = (x + delta)^2 / (4 delta), x = 1 - Fr^2 (delta not
      chosen; the first form shown to AW, [x + sqrt(x^2 + delta^2)] / 2, is dropped: sensitivity
      above 1 at low Froude and an energy shift at every depth). It settles the shallow-trunk problem
      only. NOT BUILT.
    - NOTE ON THE FADE AND THE GRAIN BACKWATER NUMBER (AW asked, 2026-12-05):
      `note-froude-fade/froude-fade.tex` and `.pdf` (6 pages; figures `fade.pdf`, `grain_kernel.pdf`, `scales.pdf` from
      `analysis-froude-fade/fade.py`, `kernels.py`). B_D = h / (D S), AW's group (the backwater length in
      grain diameters), named there the "grain backwater number" (my proposal for the name; a member of
      Shaw and McElroy's B_w = H / (S lambda)). The smoothing (x + delta)^2 / (4 delta) is the mean of the
      ideal rule over an even spread of local 1 - Fr^2; delta = 3 sqrt(3) zeta_rms / h for relief along
      the flow between a few depths and the backwater length; grains (flat spectrum):
      delta_g^2 = 108 c_sigma^2 c_l (D/h)^2 [D / (c_s h) - 1 / B_D], about 3 (D/h)^(3/2) with the
      assumed c_sigma 0.5, c_l 2, c_s 6 (an earlier figure of 0.9 given to AW in conversation was a
      rough one and is superseded). AW's goal: kernels for several scales (grains, bedforms, bars) with
      a smooth passage among them; the note states the sum in variances and leaves the kernels' shapes
      underived. Literature read by an agent, not by me. NOT BUILT, NOT TESTED.
    - FADE LENGTH (AW asked, 2026-12-05; `analysis-froude-fade/fade_length.py` and output): delta is a
      width in 1 - Fr^2, not a distance (AW: "my conceptual error"). The distance over which a profile
      crosses the band is L_fade = (2/9) delta^2 h / dS (dS: bed slope less friction slope there;
      checked numerically, within 7 % for delta up to 0.1): a fraction (2/9) delta^2 of the backwater
      length. Grains alone, threshold of motion: L_fade / D = 2 (D/h)^3 B_D (1 - 6 S): 5.0, 1.9, 0.6
      grain diameters at slopes of 0.03, 0.01, 0.003, all shorter than the short cutoff of 6 depths that
      the estimate of delta_g assumes, so it is not self-consistent there (the fade in physical space is
      then no shorter than a few depths). Also `collapse.py` (delta_g against h/D: one line for any
      Shields stress) and `relief.py` (the grain relief felt, zeta_rms / D).
    - TRANSFER FUNCTION for the fade's width (AW asked, 2026-12-05; in the note, section "From the
      width to a length, and the transfer function"): delta = delta_g = 3 (D/h)^(3/2) sqrt(1 - c_s S),
      grains alone (other relief adds in variance); without relief delta = 0, the ideal rule. A first
      version added a term for "the flow's own length" (a crossing of critical flow takes a few depths),
      delta_h^2 = (9/2) c_h S. WITHDRAWN the same day on AW's objection ("flow only should be an
      instantaneous (approx) hydraulic jump"): that length is not a spread of Froude numbers, and it is
      below the model's cells (`analysis-froude-fade/transfer_withdrawn.py`, kept as a record). The
      smoothed rule lowers the energy head felt below the band by delta^2 h / 18 (checked numerically).
      THREE CASES, in the note at AW's request (section "Three cases of a crossing of critical flow"):
      (1) theory, zero length, delta = 0, the baseline; (2) real water over a smooth bed, a crossing a
      few depths long, set by the flow; (3) a rough bed, a spread of local Froude numbers. AW: (1) drops
      out and (2) and (3) both remain. (3) is derived (grains). (2) is OWED: it needs its own derivation
      (non-hydrostatic flow near critical depth, or measured modular limits); the withdrawn
      length-matching term was the only estimate and is not to be used as it stands.
      NOT BUILT.
    - DISCHARGE EACH STEP, BUILT (agent, 2026-12-05; brief `PROPOSAL-discharge-each-step.md`, approved by
      AW; commits b633fff, 144acbd, c1766d8, b131db6, 209e616, 4149575; suite rerun by me: 595 of 595;
      its other numbers are the agent's; notes `analysis-discharge-each-step/NOTES.md`). All three solvers
      read `Q`, `B` and each head's boundary before every step. A head carries a supply `Q_s_0` (node
      field; `net.set_Q_s_0(value, head=None)`, which removes that head's slope) or a slope `S0`; both at
      once raises `OverconstrainedHeadWarning`; `set_supply_from_slope` on the processes converts once.
      GRLP's passage between supply and slope stays where it is exact (diffusion solver, GRLP adapter).
      A junction that loses water: `DischargeContinuityWarning` at 1e-12. NO FLOW, NO CHANGE as an
      outcome (AW: not a rule): where Q = 0 the evolving channel takes the limit Q -> 0+ (depth zero, no
      transport); 1e-9 of the discharge gives the same beds as zero within 8e-8 m. Where discharge does
      not change, results are identical to the bit.
      FOUND, NOT FIXED: (1) at small positive discharge the evolving channel's Jacobian worsens as 1/h
      (condition number 6e2, 4e6, 3e8, 2e10 at 1, 1e-3, 1e-6, 1e-9 of the discharge; more parts per
      step): the case a scaled depth eta = h / h_ref(Q) would cure (idea of the same day, checked in
      `analysis-scaled-depth/`: a standard normalization, this use not found; NOT BUILT). (2) in the
      finite-volume and diffusion solvers a dry branch's bed keeps moving by a third of its last change
      each step: the BDF2 history. (3) a large tributary brought back in one 20-yr step does not
      converge (1-yr steps do). (4) a held supply at a dry head still enters, and in the diffusion
      solver its conversion to a slope divides by zero discharge. (5) terms with no finite limit as
      Q -> 0: S/h in the fitted weight, Hp/h in the Rouse layer, the face ratio below a dry cell.
      Not done: `set_S0`; the GRLP adapter and `TransportLimitedRate` still need `S0`.
    - AGENT (A) REPORTED (commits b0bb23a, 7c5d221, c13f118; suite rerun by me: 603 of 603; its other
      numbers are the agent's; `analysis-zero-discharge-limits/NOTES.md`). Fitted weight now formed in
      rho = 1 / r (psi regular at rho = 0); Rouse layer in Hp / max(h, Hp); four masks removed. Results
      with discharge everywhere change by at most 2e-12 relative. TERM 3 NOT FIXED: the ratio carried to
      a face has no finite form (below a wet cell whose upper neighbor dries, the carried hydraulic
      radius grows as (R_i / R_u)^(1/4): face load 43 to 7,346 times the cell's own at 1e-3 to 1e-12 of
      the discharge); `term3_check.py`. BDF2 RESTART built (own commit 7c5d221, AW to keep or drop):
      any change the integrator did not make (Q, B, head supply or slope, base level, water surface
      there, or a bed written by another) drops the history; dry-branch creep 0.18 m -> 0; consequence:
      a model in which another process writes z every step is first order throughout.
    - STAGE 2 OF THE SCALED DEPTH: AW wants it ("Normalizing by the normal flow depth seems clever. I'm
      in"): the section's formulas written in eta = h / h_ref so that discharge cancels analytically
      (friction slope S_ref eta^(-10/3); velocity u_ref / eta; E = h_ref [eta + Fr_ref^2 / (2 eta^2)];
      at Q = 0 the flow equation is normal flow, no special case). To be sent as its own job AFTER
      agent (B) lands and its branch is merged. AW's preference for h_ref: the normal flow depth.
    - AGENT (B) REPORTED: SCALED DEPTH, STAGE 1 (branch `feature/scaled-depth` in
      `~/models/FluvTree-scaled-depth`, commits 25afcb1, 4702d45, 48ec7b4, 299bf5b; suite rerun by me
      there: 601 of 601; NOT YET MERGED, wait for the source agent to leave this worktree). Newton in
      eta = h / h_ref, h_ref the normal depth at the start of the solve (K, the width, the floodplain
      slope below; rounded to a power of two), columns scaled only; whole suite equal to the bit.
      Condition number at 1e-9 of the discharge 1.7e10 -> 4.6e5, flat in discharge. BUT the parts per
      step did NOT change (18, 30, 31): MY HYPOTHESIS WAS WRONG, Newton does not care about the
      conditioning of a column scaling; the parts come from the change of discharge at the junction
      and from a stall of ponded nodes. A start value h (Q_new / Q_old)^(3/5) cut 31 parts to 19 (not
      built). STAGE 2 ASSESSED: hydraulic terms become regular in eta; the fitted weight, exchange,
      relaxation rate, Rouse layer and the face below a dry cell stay singular (bank height does not
      scale with Q); the Q = 0 energy row has no root under a pool; 150 to 300 lines; it would not cure
      the stall. AW had said he is in on Stage 2 BEFORE this report: put the finding to him.
    - **THE EXCHANGE FRACTION DECIDES IT (2026-12-06; dynamic width; mine).** AW: GRLP aggrades,
      steepens and so widens; the dynamic model's channels fill and NARROW; he asks whether that
      is so, whether GRLP's equilibria can guide the derivation, about floods of several stages,
      about the experiments' scaling, and for a way forward. MEASURED
      (`docs/analysis-floor-mobile-bed/NOTES.md`, last section): the aggrading cobble case runs in
      ONE PART PER STEP, aggrades, steepens and widens (368 to 443 m, depth 0.739 to 0.627 m, banks at
      the depth) where Xi > about the fractional oversupply: at supply 1.25, Xi 0.2 fails and 0.3
      runs; at 1.5, 0.4 fails and 0.6 runs (predicted before run). At Xi 0.1 it fills and narrows
      (a 1-cm rise against the banks: width rate -33,900 m/yr). So his statement holds, and the
      model already has GRLP's behavior in the limit of full exchange. READING put to AW: GRLP
      assumes three things at once (width at threshold, banks at the flow's depth, deposit spread
      over the valley); the dynamic model relaxes each at its own rate, and the one that fails is
      the banks keeping up, whose rate is Xi. Field Xi is 0.004 to 0.15 (memory note), so a constant
      Xi from migration at equilibrium is too small under aggradation.
    - **OBSERVATIONS OF AGGRADATION (2026-12-06; two Opus agents; THEIR readings, not checked by
      me).** `docs/analysis-aggradation-observations/FIELD.md`, `EXPERIMENTS.md`. AW's picture
      (deposition first and strongly along the banks, narrowing that keeps pace, depth kept, then
      braiding) put to the record: SUPPORTED: bar tops build to the water surface; the floodplain
      rises with the bed (gravel by competent overbank flow: Chehalis); the braided end state;
      mobility as sediment flux over section, inversely with bank height. CONTRADICTED for
      noncohesive gravel under real excess: the thalweg and whole active bed fill first (Redwood
      Creek; Madej et al. 2009 flume), banks get lower, the channel WIDENS by bank erosion (Pine
      Creek 35 to 75 m; Tofelde et al. 2019: supply x2 gave width +83 %, slope +11 %); narrowing
      with depth kept only with strong (vegetated) banks or suspended load. Slope rises far less
      than a fixed geometry predicts. TEST DATA: Tofelde 2019 (SEAD doi:10.26009/s0ZYPUYN), Johannot
      and Recking 2026 (doi:10.57745/QM4ZOO), Eslami and Radice 2025 (Zenodo 14883164: 1-D
      aggradation at 1.55 to 3.2 of capacity), Redwood Creek sections, Elwha, Chehalis lidar.
      NOTE: this also bears on the static-width decision (gravel does reach the floodplain by
      overbank flow); AW accepted that limit, not reopened by me. NEXT: AW's direction.
    - **DYNAMIC WIDTH: LOCALIZED BED CHANGE (2026-12-06, design dialogue with AW).** AW's picture of
      oversupply: bars, threads, a broad shallow steep braided planform that still passes sediment;
      he asks for "a smooth, mass-conserving, and geomorphically consistent way". His idea: the
      ray-isovel experiment (stress and capacity across the section; less supply: the middle cuts and
      the channel narrows; more: a mid-channel bar and threads). He agreed to my proposal: (1) run
      it, (2) split in-channel bed change into thalweg change and width change by what it shows,
      (3) let the OTTAR bank law broaden, (4) test on the cobble case. STEP 1 DONE (mine):
      `docs/analysis-ray-isovel/NOTES.md`: the load is carried evenly over the bed except about 1.5
      depths at each wall (bed width less effective load width: 2.17, 2.64, 2.82, 2.90, 2.95 m at
      width/depth 4 to 12, depth 1 m). So the section's stress localizes bed change strongly in
      narrow channels and hardly in wide ones (extrapolated to wide, not run). AW: unify narrowing and aggradation;
      "Try the first form first. The second will be important for feedbacks and for developing
      river terraces." FIRST FORM TRIED, TAKEN OUT (mine; NOTES.md there, last section;
      `bank_strip_trial.diff`): it does not carry the cobble oversupply. FOUND: at the head a rise of
      the thalweg against its banks of 5 cm (of 0.74 m) takes the channel's load to 0.355, 10 cm to
      ZERO (water over the banks lowers the energy slope; the bed stands at 1.2 of critical), and
      the width's balance is between two rates of about 35 km/yr, so 1 cm swings it by tens of
      km/yr. NEXT: AW's word; my reading: what matters is keeping the banks at the flow's depth as
      the bed rises (bar tops building to the water level), not where the deposit lies. The code is in `~/models/ray-isovel` (his; untouched), env
      `fenicsx-env`.
    - **STATIC-WIDTH PHASE CLOSED; DYNAMIC WIDTH BEGINS (2026-12-06).** Item (4): AW: "It is an
      uncommon case"; no easy cure; he agreed to a warning: `SupercriticalJunctionWarning`, once per
      junction, solve unchanged (suite 675 passed). AW: "Then let's go to dynamic width. What needs
      to be done here, fundamentally, in order to have runs that run." KNOWN AT DYNAMIC WIDTH:
      (a) aggrading cobble (supply 1.25): channel fills, cell erased, flow over the valley at
      Shields 0.38 of critical, load zero, head takes the supply
      (`docs/analysis-floor-mobile-bed/agg_diag.py`); (b) fifth step after a discharge cut (deposit
      at the junction, cells just over bank); (c) the gravel fill case; (d) the face below a
      tributary's end (ran away only with a reverted change). My reading put to AW: one family,
      what a cell does once its channel has filled, and channel loss and formation as events
      between parts.
    - **AW IS FINISHING THE STATIC-WIDTH PHASE (2026-12-06): "We had five items. I closed some and
      now we have seven. No: I am finishing."** DO NOT GROW THE LIST. The five, and where each
      stands: (1) immobile bed in a held channel: CLOSED (known limit, `ChannelFilledError`);
      (2) jump on a mobile bed: CLOSED as that limit; (3) confluence on 10-m nodes: CLOSED (runs at
      equilibrium and under degradation; deposition is the limit); (4) supercritical tributary:
      OPEN, AW's call, my recommendation to leave it; (5) fixed width at twice the supply: CLOSED,
      mine: runs five 50-yr steps in one part each
      (`docs/analysis-small-discharge/held_twice_supply.py`). Verification chores and later-phase
      items are NOT to be put in front of him as items of this phase.
    - **PARTS LIMIT; PROPER MOBILE CONFLUENCE (2026-12-06; held width).** `max_parts=100` (AW asked
      for a default from cost, user-set) and `StepStalledError` (d38de0e): mine, of the suite's 1,711
      steps 96 % take one part, the most is 18. Opus agent's mobile confluence merged
      (`docs/analysis-mobile-confluence-held/NOTES.md`, `tests/test_mobile_confluence_held.py`; ITS
      numbers): equilibrium holds (thalweg change 0) and supply x0.9 degrades in one part per step
      on 1000, 100 and 10 m (100 against 10 m: 0.0006 to 0.0020 m); EVERY perturbation that deposits
      fills a head: supply x2 and trunk below threshold in all runs, supply x1.1 once the step is
      short (the long step hides it). Its hypothesis, untested: a bankfull held channel has no
      margin; any rise of the bed sends flow over the banks and the disturbance grows. AW's
      prediction ("it will error out") held for deposition. Suite 674 passed; `--width fixed` 545.
      AW (2026-12-06): "It is acceptable." A held channel at bankfull that cannot aggrade is the
      accepted limit of the static-width phase. WITH AW: the supercritical tributary.
    - **JUMP RERUN AND THE "FILLING" ERROR (2026-12-06; held width).** Sonnet agent's rerun merged
      (`docs/analysis-floor-mobile-bed/JUMP-RERUN.md`; ITS numbers): the jump with 1-m banks ends in
      `ChannelFilledError` in 4 of 6 runs; with defaults on 100- and 10-m nodes it stopped with "does
      not converge" at banks of 0.0125 and 0.10 m. AW agreed to my proposal: where no length of step
      converges and the forecast kept from the last converged part has a held channel's banks gone
      before the step ends, the error is `ChannelFilledError` in a "filling" form (node, bank height,
      rate, time left); else the old message. BUILT; mine: the 10-km jump on 100-m nodes, defaults,
      now stops so at node 40 after 69 parts. Suite 670 passed. SEEN, NOT TOUCHED: a part accepted
      under-converged at the least length lets the step go on in parts of that length without end.
      OUT: Opus agent a01fe36e00fd04aeb, worktree `~/models/FluvTree-mobile-y`, branch
      `analysis/mobile-confluence`: a proper mobile confluence at held width (AW predicts it errors
      out). WITH AW: the supercritical tributary (how common is steep into steep?).
    - **10-M MOBILE Y, LOOKED AT (2026-12-06; held width; mine).** It does not advance because the
      tributaries' beds are immobile (load 0 at Froude 0.5) and each head is fed 1 m3/s: the head
      cell (30,000 m3 under its banks) fills within the 0.001-yr step; half the step runs in 3 parts.
      The filling channel again, set up by the harness's supply; not the junction, not the 10-m
      nodes (`docs/analysis-section-below/mobile_y10_diag.py`). NOT YET RUN: a mobile confluence on
      10-m nodes whose beds move and whose supplies the channels carry. A Sonnet agent
      (a43af013c8b99520c, worktree `~/models/FluvTree-jump-rerun`, branch `analysis/jump-rerun`) is
      rerunning the mobile-bed jump cases to see whether they end in `ChannelFilledError`.
    - **FILLING CHANNEL: DIAGNOSED AND LOOKED UP (2026-12-06).** Mine
      (`docs/analysis-small-discharge/immobile_diag.py`, held width): an immobile trunk (Shields 0.79
      of critical, load 0) below a tributary still delivering; banks shrink at the junction, then a
      channel reaches bank height 0.0000 m and the step takes thousands of parts (2,027 in 60 s).
      The face rule makes no difference. AW's guess (a positive feedback that fills the channel)
      fits. LITERATURE (two Opus agents; THEIR readings, not checked by me):
      `docs/analysis-channel-filling-literature/MODELS.md`, `PHYSICS.md`. HEC-RAS and SOBEK-RE stop
      with an error when the channel fills; HEC-6, SRH-1D, Parker (e-book Ch. 15) deposit over the
      floodplain too; MAST-1D re-cuts the channel and moves the sediment to the floodplain; COURLIS
      holds the bed below a jump. Field: sediment plugs (Middle Rio Grande), avulsion by in-channel
      aggradation, Pitlick et al. 2013 (gravel flume, channel too wide for its discharge aggrades).
      Real threshold channels widen, fine, braid, steepen or avulse. Bed equation degenerate (not
      ill-posed) at threshold: the agent's own derivation. AW DECIDED (2026-12-06): gravel does not reach the
      floodplain; with one grain size a held channel "is simply doomed to fill, and I think should
      be a cause for a warning, and or just an error and known failure. In order to make this
      stable, we need to have multiple grain sizes. And or we need to have a laterally mobile
      channel." BUILT: `ChannelFilledError` (the diagnostic case now stops after 9 parts in 3 s, with
      the node, the cause and what changes it); tests `tests/test_held_channel_fills.py`. My
      floodplain-deposition recommendation is WITHDRAWN on his argument. Multiple grain sizes: a
      later phase, his to call.
    - **STATIC-WIDTH PHASE (2026-12-06). AW: "I have been on a mission to close all of its hydraulics
      and morphodynamics before going beyond."** The aggrading cobble case is DYNAMIC width: recorded,
      not his to decide now. Every case brought to him names its width mode.
      TESTS BY MODE: `python tests/run_tests.py --width fixed` (537 tests, about 90 s) and
      `--width dynamic` (418); `tests/conftest.py`, `tests/width_modes.json` (754ec13). Of 248
      static-width tests 185 are fixed-bed flow: discharge each step, zero and small discharge, the
      common source, mobile confluences and the faces are tested at dynamic width alone.
      RERUN AT A HELD WIDTH (mine): (a) discharge cut (`docs/analysis-small-discharge/held/`): the
      run fails in its FIRST step for every cut of tributary 1 below f between 0.46 and 0.48, where
      the trunk's bed falls below its threshold of motion (predicted 0.476): the known immobile-bed
      stall. (b) junction refinement (`docs/analysis-section-below/junction_refine_held_*`): runs in
      one part per step; bed 1 km above the junction first order in cell size (0.087 / 0.067 m from
      1 to 0.5 km). (c) the 10-m mobile Y was at a held width already: it does not advance.
      (d) the face below a tributary's end: not rerun (needs the reverted efad04b).
      STATIC-WIDTH LIST NOW: immobile bed in a held channel (SERIOUS: any fall of discharge below
      threshold stops the run); jumps on a mobile bed (serious); 10-m mobile Y; supercritical
      tributary; fixed width at twice the supply. NEXT ACTION: AW's word on which first; my
      recommendation the immobile bed.
    - **FLOOR'S RULE SET; AGGRADING COBBLE DIAGNOSED (2026-12-05, evening).** AW: "Sure. Make it
      the rule." `_floor_anchor_rule = "last"` is the solver's rule (4649ac5; the floor itself still
      off by default). AGGRADING COBBLE (dyn-up-agg, supply 1.25, defaults, 1,000-m nodes; mine,
      `docs/analysis-floor-mobile-bed/agg_diag.py` and `_output.txt`): after the first 1-yr step
      5 of 10 cells have NO CHANNEL, they alternate with cells whose channel incised, the flow over
      the valley is 0.23 m deep at a Shields number 0.375 of critical (the channel at the start:
      1.206), the load is zero at 8 of 10 nodes, and the head takes the supply (+30 m in year 1,
      +96 m by year 4). So: AW's guess holds, it is the threshold of motion, reached by losing
      the channel. NOT the floor or the fit. OPEN, AW's to steer: what a threshold channel should
      do under oversupply (widen, steepen, or lose its channel).
    - **ALL THREE AGENTS MERGED (2026-12-05).** `feature/junctions` merged (74287fc; suite 665 passed,
      0 failed, my run). BUILT: `fade_width` argument (default 0, the ideal fade) for a level felt
      from below (base level, and the level junction); wet-dry face weighted by the share of
      discharge (the agent's: face load 0.9808 of the cell's own at 1e-12 and at 0, against 7,346
      times before). The agent's: shallow-trunk far error 0.33 -> 0.097 (100 m), 0.023 (10 m); F2
      tributary 0.55 -> 0.073; F2 trunk node unchanged 0.2955. NOT BUILT / OPEN: sediment face
      below a tributary's end carrying the section below (built, ran away on the sand Y, reverted;
      the agent recommends the flow's slope alone); supercritical arrival (three options in NOTES);
      LEVEL RULE NOT READY AS DEFAULT (7 fail, the switched-off-tributary test hangs, undiagnosed);
      the 10-m mobile Y does not advance under either rule; the bed 1 km above a junction depends
      on cell size under both rules (0.26 / 0.29 m from 1 to 0.5 km). The agent's proposals for AW:
      name `fade_width`, the form of h_s, the local integral, face form C.
      Notes: `docs/analysis-section-below/NOTES.md`. All numbers the agent's unless marked mine.
    - **START AFTER A CHANGE OF DISCHARGE, BUILT (2026-12-05; AW agreed to hold the prior state).**
      Commit 78e355f: segment field `Q_of_h` (name is my proposal), `_take_state` rescales h by
      (Q/Q_of_h)^(3/5). Mine, rerun: first step after a cut to 1e-9, 31 parts not converged ->
      19 converged; 1e-6, 30 -> 19. STILL OPEN: the fifth step after the cut stops with "does not
      converge at any length of step" at both (tributary 0, deposit at the junction, cells just over
      bank); record in `docs/analysis-small-discharge/NOTES.md`, last section.
    - **FLOOR'S OFFSET: AW DECIDED "exact in bank" (2026-12-05).** D anchored at the bank height:
      in-bank flow has no shift from the range above the banks; over-bank flow above it has. NEXT
      BUILT AND TAKEN OUT AGAIN (diff kept: `docs/analysis-floor-mobile-bed/anchor_at_bank_height.diff`):
      the anchor at the bank height is wrong where the banks are lower than the top of the
      channel's critical range (F_banks_fall: D at the bank height 0 -> 0.1878 m, far error 0.085
      on 10-m nodes); it takes a critical range for a spill range. Record: NOTES.md of that
      directory, last section. AW (2026-12-05): "Your floor rule suggestion sounds like where
      I would start. Do it." BUILT AS A TRIAL, off by default: `_floor_anchor_rule = "last"` (D zero
      at the depth of the part before; at the top of its range where that depth lies in one). Mine:
      fixed-channel tests 203 passed with it on; the two-range offset errors gone (H-step, 10 m:
      0.1032 -> 0.0055, the error without the floor). NEXT ACTION: measure it on mobile beds whose
      nodes lie under a range (the agent's `cost.py`, `critical_runs.py`, dyn-jump); then AW decides
      whether it becomes the floor's rule. Record: NOTES.md of that directory, last section.
      Also 2026-12-05: `fade_width` renamed `froude_fade_width` (AW asked for a more specific name).
    - **TWO OF THREE AGENTS MERGED (2026-12-05).** `feature/small-discharge` and `feature/floor-mobile`
      merged into `feature/dynamic-width` (merge 10070ad; suite 652 passed, 0 failed, run by me).
      The junction agent (a6e1fbda890c26a1f, `~/models/FluvTree-junctions`) is still out.
      (2) Small discharge: BUILT, the width relaxation without overflow (test fails without it, shown by
      me). DIAGNOSED, NOT BUILT: the start after a change of discharge. The agent's finding: the stall
      is a ponded start that Newton cannot leave; rescaling h by (Q/Q_last)^(3/5) cures it (the agent's:
      31 parts under-converged to 19 converged at f = 1e-9) but breaks the resume-equivalence test,
      because Q_last lives in the solver's memory. The agent's recommendation, MINE TOO: write the
      discharge that the depth belongs to on the network beside h. AWAITS AW. Alternation: the
      step's odd-even mode at psi = 1/2 on long cells; `friction_fit` removes it. New: the fifth step
      after a cut raises (tributary 0, deposit at the junction).
      Notes: `docs/analysis-small-discharge/NOTES.md`; diffs kept: `rescale_start.diff`, `flow_start.diff`.
      (3) Floor on mobile beds: BUILT, the table in whole arrays and regula falsi (the agent's cost
      ratios against the defaults: 4.3-25.8 before, 1.2-4.2 after on coarse nodes; about 6 on 10-m
      nodes, unchanged), no 0/0 at no discharge, scan follows the valley where banks are low.
      Jacobian exact with the floor acting. RECOMMENDATION: neither floor nor fit ready as default.
      OPEN FOR AW: where the floor's offset D is anchored (0.55 m at a bankfull node; a step in
      section moves depth 10 % on 10-m nodes); the aggrading cobble case with width on its law is
      worse with both options (undiagnosed); the fit's fill-case head 528.28 m against 524.86 m and a
      refined 509.4 m; jumps on a mobile bed do not run with or without the options; whether
      `_supercritical` reads the raw energy. Notes: `docs/analysis-floor-mobile-bed/NOTES.md`.
      All numbers in this entry are the agents' unless marked mine.
    - **THREE AGENTS OUT (2026-12-05, night; AW: "Send all of the Opus agents right now, and wish them
      luck"; his aim: "solve all the remaining major issues ... so I can go on to sediment transport and
      morphological evolution").** Each in its own worktree and branch, all from 6b1a714:
      (1) `~/models/FluvTree-junctions`, `feature/junctions`: ONE section below each node for the flow
      row and the sediment face; the Froude fade (ideal by default, a width as a constructor argument);
      the face below a tributary's end; the wet-dry face (Term 3); stretch: a supercritical arrival
      that sets the trunk. Notes `analysis-section-below/NOTES.md`.
      (2) `~/models/FluvTree-small-discharge`, `feature/small-discharge`: the stall and many parts at
      small or sharply changed discharge, the start of a solve, the `exp` overflow in the width
      relaxation, the alternating depths. Notes `analysis-small-discharge/NOTES.md`.
      (3) `~/models/FluvTree-floor-mobile`, `feature/floor-mobile`: the floor and the fitted weight on
      mobile beds: cost, behavior of the mobile-bed suite with them on, Jacobian, runs through critical
      flow, and a recommendation on the defaults (not to change them). Notes
      `analysis-floor-mobile-bed/NOTES.md`.
      WHEN EACH REPORTS: review its diff, rerun its suite in its worktree, merge into
      `feature/dynamic-width` one after another with a merge commit (never squash), rerun the suite
      on each merge. Decisions I told AW I would take unless he objects (he did not): keep the BDF2
      restart; a channel source goes on the single surface where a cell has no channel (NOT YET BUILT:
      mine to do after the merges); the level junction becomes the default once agent 1's version
      passes the confluence suite. AFTER THESE: morphodynamics, beginning with the three runs known to
      stall (gravel fill case; fixed width at twice the supply; a held gravel channel widened past its
      threshold width).
    - SCALED DEPTH MERGED (2026-12-05, merge commit 383dab1; suite on the merge rerun by me: 643 of
      643; the agents' other numbers are theirs). Stage 1: Newton in eta = h / h_ref (always on).
      Stage 2: `EvolvingChannelSolver(hydraulics_form="plain" | "scaled")`, default "plain" unchanged;
      "scaled" writes the hydraulics in eta and h_ref = (Q / (K b))^(3/5) so that discharge cancels
      (`_hydraulics_scaled`; derivation in `analysis-scaled-depth/NOTES-analytical-form.md`). The two
      forms agree to 3e-11 of the depth wherever there is discharge, with the same iterations and parts;
      the scaled form is about a fifth slower. Twelve zero-discharge limits came out of the scaled path;
      the transport law at zero radius, the exchange, a reach dry at both ends, and the dry energy row
      (h = 0; under a pool the normal-flow row has no root) stayed. The stall at very small discharge is
      unchanged (30, 31, 33 parts in both forms). Not fixed: `exp` overflow in `_width_relaxation` at
      very small discharge; plain-form depths alternating node to node at 1e-6 of the discharge. The
      worktree `~/models/FluvTree-scaled-depth` and branch `feature/scaled-depth` still exist (merged;
      not deleted). Not built: the start value h (Q_new / Q_old)^(3/5) that cut 31 parts to 19.
    - COMMON SOURCE, BUILT (agent; commits b960177, d198fe6, 4101301, 3fe297a, c29b65a, 38cf857,
      7745f95; suite rerun by me: 622 of 622; its other numbers are the agent's;
      `analysis-common-source/NOTES.md`). Segment fields `source`, `channel_source`,
      `floodplain_source` [m/s] and `source_channel_fraction`; `net.set_source(rate, seg=None,
      channel_fraction=None)`, `net.set_channel_source`, `net.set_floodplain_source`;
      `fluvtree.common.rates.elevation_rate(V, A, lambda_p)` from a volume rate. The evolving channel
      solves them inside its step; by default (uplift) thalweg and floodplain rise by the same amount
      (AW). `fluvtree.EvolvingChannel(uplift=, source_sink=)`. Older solvers: `source` as before;
      the two new fields give `UnusedSourceWarning`; a change of source restarts BDF2. Steady uplift:
      outflow = supply + uplifted material to 2e-10. FOR AW: in a cell with no channel,
      `channel_source` lands at b / B of its rate with b only a label (the width at erasure).
    - CLEANUP AUDIT (agent, 2026-12-05, `AUDIT-deprecated-paths-2026-12-05.md`; its trial diffs were in
      the session scratchpad): about 260 lines and six tests could go (centered energy form, face
      rules "section" and "centers", `_width_root`, rate-form exchange, dead helpers). AW: "Keep
      Rouse, and for the rest, we'll come back to them when ready." NOTHING REMOVED. Defect it found,
      not fixed: `docs/analysis-stage2-benchmark/rivers.py` puts this worktree's absolute `src` path
      on `sys.path`, and six test files import it.
    - STILL OPEN from the discussion with AW: discharge re-read each step (what is held at a head when Q
      changes: slope or supply; variability within a step); `Q`, `B`, `Q_s_0`, `S0` are still read once.
  - Still to do for a "fully working" fixed channel: AW's decision on the junction rule; relief (parked by
    AW); AW's choice of defaults.
  - Before mobile beds use `_outlet_fit`: the sediment face below the outlet node must follow it (the sand
    backwater's bed becomes first order in the cell with it: `analysis-fixed-channel/README.md`).
  - NEXT ACTION: AW says which section is next (he chunks the work; do not list later sections as "not
    done" in a report on the current one).
- **Fixed width:** `EvolvingChannelSolver(..., width="fixed")`, width from the segment field `b_engineered`,
  held; no channel erased or formed. AW: later the width may be changed by a decision imposed during a run.
- **Outside models on this machine and their records:** HEC-RAS 6.6 steady (`analysis-hecras-benchmark/`),
  D-Flow FM 1D built with gfortran (`analysis-delft-benchmark/`, `analysis-delft-overbank/`), MASCARET. Golden
  tests from them: `tests/golden/`, `analysis-golden-tests/REPORT.md`. Bed change at fixed width against D-Flow
  FM: `analysis-bedchange-benchmark/`.
- **Next, in order:** the transcritical bullet above; then Wilcock and Crowe in the dynamic gravel tests; the note of simple results (plan, A4);
  then AW's choice among what is held in the plan.

## State at the end of 2026-11-29 (the defaults named here were replaced on 2026-12-03, see above)

The record of the day, in order, with every number and file, is the Log at the end of
`CHECKLIST-gravel-river.md`. What the dynamic-channel solver (`src/fluvtree/solvers/evolving_channel.py`, branch
`feature/dynamic-width`, local only) is now, by default:

- **No seed channel.** A cell may have no channel (one surface). `_march` erases a channel that has filled, is as
  wide as 0.99 of its valley, or is as narrow as twice its bank height; it forms one where a cell with none has
  more bed material leaving than arriving, as the smallest channel that does not heal (`_nucleus`).
- **Bed material divided inside a cell by capacity** (`sediment_partition="capacity"`); faces pass the total.
  The Rouse rule is held and deprecated (`"rouse"`).
- **Width as a relaxation** towards widening = narrowing, in 16 parts of a step (`_width_relaxed`,
  `_width_relaxation`). It is slow (suite about 5 minutes) and of first order in the step.
- **Set aside by AW for later, in the code and off:** floodplain relief (`_floodplain_relief`), the blend of a
  channel into its floodplain (`channel_blend`). His words to keep: the "discrete definition of channel versus
  floodplain is something that we need to find a way to actually truly blend, rather than simply finding better
  and better patches for."

Checks: `analysis-working-code/` (budget over 2,000 yr; against the base model), `tests/test_dynamic_runs.py`.
What AW has asked for next, in his order: the sand-bed river with the same recipe; then a tightening of the code,
"which may result in a fairly complete rewrite". Until then messy is accepted. Open: speed of the width
relaxation; the realistic case has no independent target but its own steady state; `AUDIT-decisions-vs-code.md`
items 5 and 7.

### Added 2026-11-30 to 2026-12-02 (the defaults above are unchanged)

- **2026-11-30:** the sand river runs with the same recipe, and confluences work (`analysis-confluence/`,
  `tests/test_dynamic_confluence.py`).
- **The sand backwater (AW's first target) and the energy equation.** Under the default (energy slope at a
  center from the node above to the node below; sediment through a face section) the sand backwater stalls on
  an alternation of the energy line. Trial options in the solver, all off: `_energy_form` ("centered",
  default; "step", the standard step; "blend"), `_face_rule` ("section", default; "centers", the cells' own
  capacities weighted `_face_upwind`; "upwind2", a three-cell face with `_face_kappa`, `_face_limiter`),
  `_friction_weight`, `_allow_rising_energy`. Literature (four agent reports): `analysis-solver-literature/`.
  Runs and probes: `analysis-energy-forms/`. Tests of the three-cell face: `tests/test_three_cell_face.py`.
- **What is known (Log of 2026-12-02 in the checklist has every number):** the standard step with the mean of
  two cells at the face is close to singular where banks respond within a step (channel shape is then left to
  the energy equation and needs its condition at the head). The standard step with the three-cell face
  (kappa -1 or 0, no limiter) is well conditioned, returns from all six cases and from the gravel fill case
  (2,000 yr), and is closer to the base model than the default (gravel 0.058 m against 0.149 m).
- **Open there, for AW:** whether to make the standard step with the three-cell face the default; my three
  choices in it (mean of two cells at heads and confluences, the cell's own load beside a channel-less cell,
  only Qc and Qf extrapolated); negative face loads in trial states of gravel near its threshold of motion
  (the two limiters tried both break the small-step run); lone channel-less cells near the backwater's outlet.

## Why this work exists

AW wants FluvTree to (1) honor valley walls for any river type, (2) compute backwater, and (3) let the channel
evolve inside its valley, so that lakes and backwaters fill realistically, while returning to GRLP wherever GRLP's
assumptions hold. The physics stays in the closures; general code owns geometry and numerics. AW's research runs
(MississippiTerraces) will move to this once it surpasses the frozen sand branch.

**How the work came to be what it is (AW's own account, 2026-11-27).** It began as the backwater, "one of 4 or so
steps to create a more modern river long profile tool", continuing models he had written and concepts he already
understood. The backwater exposed an inconsistency between an equilibrium hydraulic geometry and changing shear
stresses: where the stress drops, the equilibrium relation gives "unrealistic, deep, narrow channels" (the gravel
test river: 103.687 m wide at a friction slope of 0.005, 7.064 m at 0.0005), and the thalweg then forms an adverse
slope (`NOTE-grlp-geometry-response.md`, `DESIGN-thalweg-and-floodplain.md`). Hence "we had to separate the channel
and floodplain elevations in a way that was different from what we did inside GRLP and SRLP", and the work since
has been how to do that well: width as a state, the notch, and where arriving sediment goes. The partitioning of
sediment between channel and floodplain, with dynamic width and depth, is a project he had long considered; the
long profile is a step beyond it. On this project the physics was not known in advance. AW: "I think we're finally
close to the end."

**Map of what is core and what is parked (proposal for AW, 2026-11-27): `docs/OVERVIEW-back-to-basics.md`.** Three
levels: GRLP; GRLP with backwater; channel and floodplain with `Xi`. Width at equilibrium in all three; width
dynamics and channel inception parked.

**Final build plan (2026-11-27; building starts on AW's word, not before): `docs/PLAN-dynamic-width-build.md`.**
Stages 0 to 6, the tests of each, the risks, and the decisions D1 to D5. Nothing in it is built. The "Next actions"
list below predates it; the plan supersedes that list.

**State of the build, 2026-11-28.** Branch `feature/dynamic-width` (on `feature/evolving-channel`),
local only; solver at f269b62 plus documents; suite 253 passed. **Sediment crosses each face at the capacity
of the section there (AW's proposal, 2026-11-28; `analysis-face-sections/README.md`), and every energy slope, of a
face or of a center, is a drop of the energy line (AW, same day; `analysis-centered-slope/README.md`).** **Read `docs/NOTE-filling-channel.md` first: it is the
current account.** Stages 0, 1, 2 closed. **Stage 3 in progress** (`analysis-stage3-closing/README.md`).

What the solver is now: `EvolvingChannelSolver(network, closure, Xi, k_w, k_n=None, ...)`; unknowns of the Newton
iteration `(z_t, z_f, h)`, with the width of each cell solved exactly on its own equation at every trial state
(`_width`) and differenced through its root in the Jacobian; two lower bounds inside the solve (width at least
twice the bank height; bank height at least one grain, as a complementarity in the floodplain's row); arriving
the sediment crossing a face from the section at the face (`_faces`: mean bank height and width of its two
cells, the energy slope between its two centers (`_face_slope`), the depth that carries the discharge); every
center carrying the discharge at the drop of the energy line from the node above it to the node below (a head:
the face below it);
sideways movement inside a cell, between its two faces, by `_arriving` (AW's rule: water returning to a channel brings its share of the floodplain's load;
water leaving a channel carries the concentration of the layer above its banks, by the Rouse profile of
`closure.load_above`; supply at a head divided as the head section's transport); `last_substeps`,
`last_iterations`; start refused, with the workable `k_w` and `k_n` stated, if the width law has no equilibrium
wider than 2:1.

AW's rulings today: equilibrium relation only in the base models; Diamond Fork's `k_E` not representative, `k_n = 8
Xi` stands; refusal at the start agreed, with guidance (done); widening and narrowing only while the flow runs
(hydrograph a possible later step); "We can never have channels shallower than 1 grain depth"; a first guess for
sand is the next equilibrium; closed cells reopen if their equilibrium has a channel (agreed; now implicit in the
bounds); the convergence variable to be examined later (plan, parked items); "take it through your best course of
action here in stage 3"; **the arrival rule (Rouse profile for water leaving a channel; a sheet funnels into a real
channel below; supply divided at the head); a channel that fills is acceptable (it stands in for avulsion; sheet
flows organizing into braids is held off); GRLP and SRLP should match the dynamic channel when its lateral
mobility and width adjustment are appropriate to them; fines, which build floodplains, are absent (plan, Sect. 8).**

**AW's rulings on the face sections (2026-11-28).** Accepted: the face's flow depth solved so that the face carries
the discharge ("simply necessary"); the outlet cell's own section for what leaves; exchange and width law at the
cell's own section. NOT accepted: the reach's friction slope from its upstream center alone ("this feels like a
definite problem. We should consider averaging either at cell centers or cell faces"). His rule in its place: "it
sounds like the answer is to calculate the energy slope on the faces"; built at f269b62
(`analysis-centered-slope/README.md`).

**AW's rulings on the centered slope (2026-11-28).** The head's slope is that of the face below it, the energy
line extended upstream in a straight line (accepted: "I agree with your approach on the upstream boundary
condition ... effectively, as you note, making a ghost node for constant slope"; a ghost face set by the supply
was tried first at his word and set aside, `analysis-centered-slope/README.md`). A trial state with the energy
line rising downstream is refused (accepted: total energy falls downstream). Gravel agreement is a readout and
not a goal ("let's allow gravel progress to fall out of progress on making the equation and discretization
better"). A center's depth as the mean of its faces' depths (a step towards his staggered proposal) was tried and
set aside, same README.

**Mine, awaiting AW (2026-11-28, centered slope):** at a confluence each node above counts by its share of their
discharge (flow solver only; he asked what "counts" meant and has not ruled).

**Mine, awaiting AW:** within his arrival rule, Ferguson and Church for the settling velocity, the Rouse profile's
base at 0.05 of the depth, uniform velocity, the concentration taken at the upstream section, and the supply
divided as the head section's transport with the total held; the 2:1 lower bound on width during a run; D1 (GRLP or SRLP with a backwater left in place, marked); D3 (`k_n` default, with stage 2's
numbers); the scaling of the width residual; tolerance 1e-6 m.

**Independent checks and other codes (2026-11-28).** `analysis-existing-codes/README.md`: six agents' survey; no
code usable as a dependency. `analysis-mascaret-check/README.md`: MASCARET's steady kernel runs from Python (conda
environment `mascaret`); fixed-bed water surfaces agree in bank (3.3 mm at normal flow) and differ by 26 to 29 mm
overbank (Debord against divided channel, hypothesis). AW: MASCARET as the independent check of the flow; MAST-1D
as the comparison for the channel-floodplain model (not yet run; no license, so run and read, not copied).
The Debord formula is built as an option of the flow alone, off by default (`floodplain_interaction="debord"`,
cffe05a, 257 tests; `ENHANCEMENT-channel-floodplain-interaction.md`); with it the overbank difference from MASCARET
is 5 to 6 mm. AW: under Debord the stress is `rho C_f u^2` of the part's own velocity (built, 259 tests; the
floodplain by the same rule is my extension, for him). Not yet run morphodynamically; the overbank backwater of
the check is slow to solve with or without it (not diagnosed). He may go to a resolved cross-section (ray-isovel, flow tubes) before adding more to the two-part section,
and wants solution methods kept ordered by complexity and run time.
**Gravel transport laws (2026-11-28).** AW's guess that the threshold of motion stops the gravel run once a
channel fills is supported (`analysis-gravel-threshold/README.md`: sharp law 8.95 yr in 330 s; tapered 910 yr;
Wilcock and Crowe the end, 2,000 yr). The gravel closure now takes `transport_law` (147460a, 271 tests):
`wong_parker` (default, for equivalence with GRLP), `wong_parker_tapered` (power-law tail joined in value and
slope; m = 7.5 joins at 1.2 tau*_c, the self-formed channel's stress), `parker_1990`, `wilcock_crowe`.
Literature and the math: `analysis-threshold-literature/README.md`. Names and the default exponent are mine,
for AW. **Diagnosis of the failed solves: `analysis-gravel-threshold/DIAGNOSIS.md`.** Early failures: the
floodplain's load being exactly zero (taper on the floodplain's load alone moves the first failure from 0 to
870 yr). The width equation has several roots and a cliff at the bank threshold (widening time 1e-6 yr), and the
residual jumps when a root ceases to exist. Late failures (640 to 870 yr): a channel closing, at the solver's own
two bounds (bank at one grain, width floor). AW: "any binary switch in any of these functions will cause things
to break"; keep the near-threshold channel as a special case for GRLP. A taper on the widening law is built as
an option (`bank_taper_exponent`; must exceed 9 or the channel goes valley-wide with fast banks) and does not move
the stall. **What every continuous-law run now stops at: one cell's channel at its floor (0.06 m) with its bank at
one grain, the solve a factor of two short of tolerance.** AW's decisions: stay with Newton; **the seed is
as deep as the floodplain's roughness height (from its Manning's n) and 20 times as wide, a first guess** (built,
273 tests; gravel 0.2045 m by 4.09 m). With it and instant banks the stall moves from 820 to 890 yr to about
984 yr (not removed; an earlier line of mine said it was). The seed's depth goes as n to the sixth power (4.2 m at
n = 0.05): it needs a limit before use with a vegetated floodplain (AW's to set). Newton's iteration in mean
elevation and channel area was tried and is worse (`area_newton.py`). My two smooth-bound trials changed nothing and are in the solver,
off. **2026-11-29: a floodplain with relief runs the realistic-bank case.** AW: the binary split is the core
problem; keep a rectangular channel (width by the OTTAR-like laws) and give the floodplain relief, as a rating
curve's rollover implies. `analysis-doublemanning-irregularity/README.md`: his Minnesota River record allows a
floodplain relief of up to about 0.2 of the bank height and does not require it; bed relief does not show. Trial
in the solver (`_floodplain_relief`, off): at a widening time of 0.07 yr, relief of 0.05 to 0.12 m takes the
gravel run to 2,000 yr (0 failed solves at 0.08 and 0.12 m; 78 yr without). Open: the final channel depends on
the relief (114 to 65 m wide); 0.2 m fails; instant banks do worse with relief; sand not run; not yet a public
option, its size and shape are AW's to choose.
**FOR THE PAPER: `NOTES-for-publication.md` (results AW has asked to keep; add, do not prune).**

**THE HELD LIST: `CHECKLIST-gravel-river.md` (13 items; AW walks through them one at a time, in his order;
update its boxes and its log as each is taken).**

**2026-11-29, evening: the exchange as a relaxation, and the switch as the default (both AW's ideas; adb8b3a,
b2858b0; 276 tests).** The exchange between channel and floodplain is taken over the step as a relaxation of the
bank top to the water surface, `E = exp(-rho dt)`: bounded, and the GRLP state at fast migration or long steps.
AW: "you implement it into a resurfacing timescale for the fluvial surface, and it turns from an unbounded value
into a bounded exponential"; it "looks like the recent GRLP work I was doing, based on Wickert et al. (2013), for
channel vs. overbank deposit. (This is a possible later addition here; do not worry too much about it yet.)"
**Held for later, AW's: that GRLP work on channel against overbank deposit as an addition here.** It is Eq. 31
of Wickert et al. (2013, Sect. 7.4): `f_ch = f_w + f_d (1 - p_R)[1 - exp(-R h / aggradation rate)]`, the same
exponential with the burial time in place of the step. AW: the form "may help us to more rapidly incorporate
fine sediments and overbank deposits more completely" (fines are parked; this is the hook for them). With the
relaxation the very long steps go through with the switch on, so the switch is the default. **The first form of
the relaxation (adb8b3a) was wrong and slowed the filling runs eightfold; corrected in the commit after b2858b0
(DIAGNOSIS.md): any change to the solver's defaults must be checked on `relaxed_vs_rate.py`-style filling runs,
which the suite does not contain.** Target now: the cells that flicker between open and closed (flat floodplain,
70 to 130 yr; relief 0.2 m, first decades); forecasts by time integral.
**Earlier on 2026-11-29: the forecast-and-switch (AW's idea).** `DIAGNOSIS.md`, section of 2026-11-29: under a
doubled supply the head channel fills in weeks and then collapses (widening off below its threshold, narrowing
unopposed); `schematic.png` shows it. In the solver, off by default (`_switch_between_steps`): each cell's open or
closed state held through a solve, a step ended at the forecast closing. With it and a floodplain relief of 0.05
to 0.2 m the gravel run at a 0.07-yr bank speed goes to 2,000 yr (1,277 yr in 240 s at 0.2 m through `evolve`,
against 25). The switch has its own step management (`_march`). **The flat floodplain also runs with it** (1,915 yr
in 240 s alone on the machine; the "chatter" I reported was a wrong reopening test in my trial script), with a
costly stretch from 70 to 130 yr. Not solved: relief 0.3 m and 0.03 m; as the default the switch breaks very long
steps (three tests), because the exchange term reaches 75 times the channel's load at trial states with high
banks, which the old either-or was hiding. **Waiting on AW: limit the exchange by the channel's load (A), or
change Newton's safeguard (B). Next of mine: the forecast by time integrals (closing and reopening).** Failed and off: narrowing at the
start-of-step width, the width in parts of a step, the smooth bounds, the area unknowns. **The recipe that runs:
tapered transport, seed from Manning's n, floodplain relief of 0.05 m or more, the switch. Next: sand river and a
confluence with that recipe; tests for relief and switch; then make relief and switch public options with AW's
choices of shape and size.**
**Before that: with the banks widening in 0.07 yr (OTTAR's scale) every variant fails from the first step
and reaches 50 to 100 yr; not diagnosed (every census so far was at 1e-6 yr).** Then the width out of the inner
root-finder. Outputs of earlier analyses in which a channel closes predate the new seed.
`analysis-centered-slope/width_alternation_output.txt`: the width alternation at Xi = 0 is 9 times smaller with
narrowing on.

**Next actions:** (1) what is open after the centered slope (`analysis-centered-slope/README.md`, "Open"): the
alternation of channel width from cell to cell (about 3.5 %, sand, $\Xi = 0$); the gravel run at $\Xi = 0.01$
that crawls once its head fills; the first 250-yr step of the gravel river with halved supply, now taken in two
halves; the suite at 77 s (was 34 s); rerun `check_head_cell.py`, `which_cause.py` and `sweep.py` on this scheme
and bring Sects. 5 to 7 of the note up to date; run speed (AW, 2026-11-28: "At some point though, it'll be good to see
what we can do to manage run speed"; 0.07 s per step of 101 cells, nearly all in the width root-finding); (1b) cap the channel width at the valley width (AW, 2026-11-27: "Is it possible to simply cap the
maximum channel width at the valley width?"), with a rule for a floodplain of zero width; (2) run the reopening of a notch; (3) a
channel that reaches its valley walls (now refused); then stage 4, the backwater.

**Corrections made today that a reader of older notes must know:** the "filling head channel" and the
"aggradation feeds widening" feedback of the first `NOTE-filling-channel.md` and of
`analysis-stage2-benchmark/README.md` belonged to the first arrival rule; the "sediment follows the water" rule of
eaaa9a9 was replaced the same day by AW's (93dd6df).

## Which artifact plays which role

- `~/models/FluvTree` : checked out on `feature/valley-wall-width`, **FROZEN**. The research runs import its `src`
  by path and the research session appends to its handoff. Never switch its branch; never edit its code.
- `~/models/FluvTree-general-width` : worktree of `feature/general-width` (project 1, width; complete).
- `~/models/FluvTree-backwater` : worktree for everything after it. Its current branch is the tip of a stack:
  `main` <- `feature/general-width` <- `feature/backwater` <- `feature/hydraulic-radius` <-
  `feature/compound-backwater` <- `feature/evolving-channel` (current).
- All of it is **local, unpushed, unmerged, and unreviewed by AW**. Push, merge, tag: only on his word in the
  current message. Closing GitHub issues needs the same (and the `CLAUDE_ALLOW=gh_close` prefix).
- Plan of record: `docs/DESIGN-evolving-channel.md`. The two chronological notes
  (`DESIGN-thalweg-and-floodplain.md`, `DESIGN-channel-width-dynamics.md`) hold the reasoning and AW's words.
- Parameter note: `docs/NOTE-widening-coefficient.md`. Agents' readings: `docs/analysis-*/`.

## What is built (verify: `python -m pytest -q` in the backwater worktree; 194 pass at 8b0304a)

1. Width: valley width `B` against channel width `b`; `valley_confined` (default on); `FiniteVolumeSolver`;
   fixed-width gravel and sand laws; examples; README and changelog.
2. Backwater: `fluvtree/hydraulics.py` (`GraduallyVariedFlow`, standard step), bed and depths in one Newton system,
   step-size control.
3. Hydraulic radius as a closure option (normal flow; and under backwater with a floodplain).
4. `CompoundChannelFlow`: step backwater on a channel with a flat floodplain; channel geometry frozen.
5. `solvers/evolving_channel.py`, `EvolvingChannelSolver`, step 1 of the design: thalweg, floodplain and depth as
   unknowns; two bed-material stores; exchange with `Xi` (Wickert et al., 2013, Eq. 29), required input; backward
   Euler. **Incision runs at any Xi; aggradation runs for Xi >= 0.03 at doubled supply and fails where a channel
   fills** (`analysis-weak-exchange/README.md`, 8531444): the filled state has no equation in the solve, and a
   filling channel loses capacity, so Newton's line search stalls before any cell reaches H = 0. An experimental
   bound plus "fill move" is in `git stash@{0}` and `analysis-weak-exchange/fillmove.patch`; it is not a fix.

## Next actions, in order

1. Decide with AW what a filled cell does, then build it. AW, 2026-11-27: a filled cell is one elevation by
   definition; putting the old channel back at once is not physical; sheet flow and then a new channel at 2:1 is
   the principled rule. His proposal, under discussion: the channel never shrinks below a **seed**, one grain deep
   and two grains wide, which nucleates the new channel (`analysis-seed-channel/`: with the closure's default
   resistance a one-grain seed reaches the threshold of motion at 0.799 of the sheet's slope; with the hydraulic
   radius of a 2:1 slot it lags the sheet until 5 to 10 grains deep). Open in it: the solver's width is the
   threshold width for the whole discharge at any bank height, so a seed two grains wide needs the width to be
   free of that. Test when built: Xi = 0 gives "channel first, then floodplain" on aggradation.
2. Plan step 2: a backwater with the exchange (channel fills from the head of the backwater; never narrow and deep).
3. Plan step 3: width dynamics with the widening coefficient `k_w` and the narrowing coefficient `k_n`.
4. Plan step 4: a channel forming anew at 2:1; the trigger is settled (design hole 8).
5. Confluences; the research network; then the queued projects (non-erodible bed with an exponential taper;
   BDF2 at a bound, `ISSUE-bdf2-overshoot.md`).

## In flight when this was written

- **Field database for Xi** (`docs/analysis-migration-field-data/`, committed at faa128b; `rivers.csv` is tracked by
  `git add -f` because the repository ignores `*.csv`): 13 rows, 8 rivers. AW, 2026-11-27: "Save those numbers and
  we'll hold onto them." Field Xi (bed load; `xi_output.txt`): Fraser 0.15 (1943-71 erosion) and 0.062 or 0.0545 (1952-84, same-survey budget or sampled; third search, committed and checked), Jamuna 0.0982, Tanana 0.0344 to 0.061,
  Sacramento 0.0305 to 0.603 (modeled flux), Powder 0.00835, Chippewa 0.00404; laboratory 0.06 to 1.02 as printed.
  Rows 1 to 11 were checked against their sources (`VERIFICATION.md`); rows 12 and 13 (Fraser, Jamuna) were
  recomputed and not source-checked. None of the first 13 rows' Xi used a morphological flux. The third search (morphological
  methods) is done and committed at 7870517: 19 rows, 11 rivers, `MORPHOLOGICAL.md`; its Fraser rows were checked
  against McLean and Church (1999), its Chetco, Waimakariri and Ob' rows (no Xi) were not. Sources that need a
  person (Ham's 2005 UBC thesis first) are listed in its Sect. 8.
  Open for AW: Table 2 of the 2013 paper prints Xi = P/q_s with no (1 - lambda_p), against its Eq. 29; the
  reference flow for b and h; the other choices listed in `REPORT.md`.
- **Narrowing against exchange** (`docs/NOTE-narrowing-and-exchange.md`, the current account; script in
  `docs/analysis-narrowing-vs-exchange/`): Xi = (k_n/4c) Dq_s/q_s as a hypothesis.
  The Green River's k_n (0.121) is equivalent to Xi of 0.007 to 0.011, beside the Powder and the Chippewa; OTTAR's
  gravel k_n is about 30 to 2,000 times below the Tanana and the Fraser.
- **Kim and Jerolmack (2008)**: read in full 2026-11-27 (appendix excepted); notes in
  `analysis-fan-literature/KIM-JEROLMACK-2008.md` and design hole 8. Its width is imposed, so it gives no trigger;
  it gives where channels start (slope maximum), how the channelized phase ends (backfilling from downstream; a
  hole in the design), and XES 05 as a free test for plan step 4.

## Decisions AW has made (do not reopen without a new reason)

**The split (AW, 2026-11-27).** The closure's equilibrium-width relation is limited to the base GRLP and SRLP
style models (normal flow), which are kept as benchmarks. Every dynamic model (any backwater; channel and
floodplain) carries its width as a state and must not call the relation during a run. Reason: evaluated at a
backwater's low friction slope the relation narrows and deepens the channel without limit (gravel test river:
103.687 m wide at a friction slope of 0.005, 7.064 m at 0.0005). The 2:1 channel and the seed (two grains wide, one
grain deep) belong to the dynamic models only. As built on 2026-11-27 the code does NOT yet honor this: the plain
backwater (`hydraulics.py`, width at the local depth), the floodplain backwater (width held from the start) and
`EvolvingChannelSolver._section` (width at the friction slope) all use the relation. Width dynamics are therefore
no longer parked.

Valley confinement on by default, with his warning text when off. Solver names: `DiffusionSolver` (finite
difference, GRLP/SRLP), `FiniteVolumeSolver`. Imposed width field `b_engineered`. Backwater before the non-erodible
bed. Junctions share one water surface; supercritical flow deferred. Two cases in the code: equilibrium width with
no backwater, and an evolving channel with or without backwater. Track the thalweg in the evolving case. Bed
material only; fines deferred. Backward Euler for the evolving case. `k_n` optional: when not given it defaults
to a function of `Xi` (proposed: 8 Xi; `NOTE-narrowing-and-exchange.md`, Sect. 3a). `Xi` required, no default, with the table of
2013 values. The widening parameter is the **widening coefficient**. A new channel starts at 2:1. The arithmetic
cell mean is "a convenient default, not principled". GRLP's upstream sediment import after a base-level rise is a
known normal-flow limitation: GRLP issue #26, closed as not planned.

## Waiting on AW

Review of the branch stack. Newton tolerance 1e-6 m. Floodplain roughness default (the channel's). Error for an
engineered width wider than its valley. Whether unconfined runs write `b`. Rename of the frozen branch (he wants
"sand-bed" in it; exact name unconfirmed). Rename of `DiffusionSolver`. Whether to file the enhancement notes as
GitHub issues. Which form of OTTAR's noncohesive widening law (code or manuscript; note in
`~/Dropbox/Papers/Submitted/ChannelWidth/NOTE_code_vs_manuscript_2026-11-26.md`).

## Negative results worth keeping (so they are not re-walked)

- A lagged (per-step) update of the channel width is unstable; the width must be solved with the state.
- Re-solving the water surface inside each bed iterate with a local-slope Jacobian stalls; the coupled system works.
- A flux taken from the energy slope between sections grows a node-to-node sawtooth; use each section's capacity.
- Cell-scale averaging of the self-formed/wall-bound switch does not cure slow convergence; step-size control does.
- A channel frozen to its floodplain does not recover GRLP (slope 1.522 against 2.297 times initial for doubled
  supply): the bank height must be free.
- The four-case table for bank height fails in a backwater; the exchange aimed at the water surface replaces it.
- One coefficient for narrowing and migration is not supported for gravel: Xi (0.06 to 1.02, laboratory; 0.03 to
  0.15, field) against OTTAR's k_n for gravel (3e-4 to 5e-3). For single-thread sand it is tenable (revised
  2026-11-27, `analysis-narrowing-vs-exchange/`).
