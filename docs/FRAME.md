# HANDOFF (2026-12-07): READ THIS FIRST

The session's model is changing (Fable usage spent; Opus carries on). Everything needed is here
and in git; nothing lives only in the conversation.

- WORKTREE AND BRANCH: `~/models/FluvTree-backwater`, branch `feature/dynamic-width`, local, NOT
  pushed. `~/models/FluvTree` is FROZEN (branch `feature/valley-wall-width`): never switch or edit.
  Other worktrees (`FluvTree-junctions`, `-small-discharge`, `-floor-mobile`, `-scaled-depth`,
  `-jump-rerun`, `-mobile-y`) are merged and can be ignored; not deleted (AW has not said to).
- TESTS: `/home/awickert/anaconda3/bin/python tests/run_tests.py` (678 passed, about 150 s);
  `--width fixed` (static width, about 45 s); `--width dynamic`. No solver code has changed since
  8858d18 (2026-12-06); everything after is analysis and notes under `docs/`.
- RULES: `~/.claude/CLAUDE.md` (no push, tag, release or issue closing without AW's word in the
  current message; granular local commits ending with the Co-Authored-By and Claude-Session
  lines; American English; never em-dashes; numbers pasted from runs; agents' numbers called the
  agents'; every substantial reply ends with `---` and a `**Summary.**` paragraph), and the memory
  notes in `~/.claude/projects/-home-awickert-models-FluvTree/memory/` (BRIEF answers, expand only
  when asked; one step per turn; do not grow a list he is closing; name the width mode of every
  case; do not download without his word: his internet is limited).
- PHASE: static width CLOSED by AW (2026-12-06). Work is on DYNAMIC width: how a channel that
  aggrades should widen and keep transporting. It has become a design-and-evidence dialogue; no
  model code is being written yet.
- THE LIVE THREAD, in one file, newest at the end:
  `docs/analysis-aggradation-observations/DESIGN-threads-and-exchange.md`. In order: the cobble
  river fills and narrows at Xi 0.1 and runs like GRLP where Xi exceeds the fractional oversupply;
  AW's THREE-LEVEL decision (threads, belt, floodplain; single thread: all three one) with a first
  draft of balances and four open questions (NOT built, not yet answered by AW); eight literature
  and data reports by agents (THEIR readings); the Tofelde and Savi flume analyses; the lateral
  flux balance at a margin; the finding AW asked to keep (margin by diffusion = margin by
  threshold; also a memory note); the thread-closure test (undecided; my reasoning had a hole);
  the open-data listing.
- WHERE THE DIALOGUE STANDS (AW, 2026-12-07, thinking aloud): Parker's 1.2 follows from a bank at
  threshold everywhere; a bar-edged channel has only a threshold LINE, so its margin must be a
  FLUX balance (dynamic stability). My suggestion, which he took up: the missing flux is bed load
  carried sideways by flow that turns over and around bars (a degree or two would hold the
  measured margins); this needs a map-view flow field to test, and would enter FluvTree only as a
  reach-averaged closure.
- OUT: Opus agent adbe9464b0df55095, writing `docs/analysis-bar-field/NOTES.md` (AW's request: a
  schematic staggered field of realistic bars, ANUGA over it for the shear-stress field; at my
  suggestion also the real scanned bed; then whether flow steering supplies the missing flux).
  WHEN IT REPORTS: check the folder's size, commit it (raw .sww files ignored), add a short
  section to the design note, and relay to AW as the agent's analysis, briefly.
- IN: `docs/analysis-bar-field-fieldscale/` (field-scale ANUGA bar fields; committed; summarized at
  the end of the design note). ALSO IN: `docs/analysis-bar-field/` (laboratory scale; committed;
  summarized). ALSO IN: `docs/analysis-thread-lifecycle/` (thread life cycle,
  Trento and Savi NC2; committed; summarized; raw data 3.4 GB MOVED to AW's external drive
  `/media/awickert/wakpa/FluvTree-data/` (AW: "Use it liberally for data storage"), linked from
  data/; mount with `udisksctl mount -b /dev/sda` if absent). New downloads go there. NO AGENTS ARE OUT.
- IN: `docs/analysis-aggradation-observations/FIELD-REPEAT-TOPOGRAPHY.md` (field repeat
  topography; summarized at the end of the design note). TWO BAR-FIELD AGENTS STILL OUT.
- MODEL SWITCHED TO OPUS 5.5 (2026-12-07); commit lines now end `Co-Authored-By: Claude Opus 5.5`.
- ALSO OUT: Opus agent a218a0344d05c31e8, writing `docs/analysis-thread-lifecycle/NOTES.md`. AW
  AUTHORIZED two downloads (2026-12-07): "Start with Trento and then move on to Savi." (Trento,
  Zenodo 8014454, 2.6 MB; Savi NC2, Zenodo 7080126, about 767 MB; stop if over 1 GB). Goal (AW):
  "a sense of channel geometry over time": thread width and depth against age, how threads are
  born, the fill at abandonment in thread depths. Raw data in `data/` there, ignored by git.
- PUSHED (2026-12-07, AW: "Push all of your changes to FluvTree"): feature/dynamic-width to
  origin (MNiMORPH/FluvTree) at cc5026d. Before the push, one unpushed commit (bb68160) had swept in
  the two bar-field agents' unfinished folders; rebuilt without them as 10470b4; the old tip is kept
  as local branch `backup/dynamic-width-before-untrack` (1d99093). The bar-field and
  thread-lifecycle folders are untracked, in progress.
- FROM THE MISSISSIPPI-BEDROCK SESSION (2026-12-07), fetched into local branches, NOT merged:
  `notes/whitewater-junctions` (273e1b1, docs/analysis-whitewater-junctions/REPORT.md: the 9-link
  sand-bed Whitewater; DEM start overloads junctions 1.6 to 2x; small creeks in the trunk's
  backwater fill even when graded; hypothesis: the junction face mixes a 15 m creek with a 90 m
  trunk, Froude 1.12 at the creek's last node against about 0.44 from its own section),
  `notes/whitewater-fines` (44eb2e4), `feature/bedrock-stream-power` (6959046: StreamPower with K
  per node, banded solve; SOURCE CODE, tests, CHANGELOG). Clone: ~/models/FluvTree-bedrock.
  NOTES BRANCHES REVIEWED AND MERGED (2026-12-07, AW's word): f99113a, c9a45b8; the report's logs
  added (84aeb8b). `feature/bedrock-stream-power` REVIEWED AND MERGED (ea12428, AW's word):
  suite 678 passed; my independent check: banded solve equals the old loop to 2e-14 m on 665 nodes.
- SAND-BED NETWORK: BACKWATER AND FROUDE (2026-12-07; AW: "It looks like you understand."). The
  problem for sand-bed evolution on a network is nodes AT BANKFULL: just over the banks the
  divided-channel specific energy falls with depth (floodplain 30 x the channel), so a node 1 cm over
  its banks is flagged critical while its channel Froude is 0.44 (Beaver, verified:
  docs/analysis-whitewater-junctions/ybw_flow_diag_beaver_up.out). Affected: the reported Froude and
  the supercritical warning, the stability floor, and the Froude fade at a level junction (could cut
  the backwater off; NOT checked for the Whitewater runs, which use the energy junction). PROPOSED
  NEXT (not started; AW's word needed): measure on the Beaver and Elba starts the compound Froude
  number (Blalock and Sturm) and where the divided-channel energy falls just over the banks; then
  consider judging criticality by the compound criterion; start whole networks by AW's backwater
  march; small creeks in deep backwater as point inflows or fans.
- AW (2026-12-07): "If we have channel and floodplain separated, we should also separate the Froude
  numbers for both channel and floodplain ... combining them creates an unnatural supercritical
  inference." And: "bankfull in the network should mean that the bankfull flood is the same
  everywhere ... we find out what the bankful is ... where the channel is. That sets the channel
  depth." LINKS FOUND (mine, from the records): the same just-over-the-banks artifact is (a) the
  floor's UPPER range of n < mu "just over the banks" (two-bands REPORT; the 0.55-m offset at a
  bankfull node; the anchor work), (b) the fifth-step failure after a discharge cut (nodes 12 to 17
  just over bank, in-bank Froude 0.67 to 0.78, flagged supercritical; small-discharge NOTES l.136),
  (c) the Beaver junction (1 cm over, channel Froude 0.44). PROPOSED: criticality and the velocity
  head of the energy row by subsection (channel and floodplain each), and a start whose bank height
  is the depth of ONE bankfull discharge solved with backwater through the network. Awaiting AW.
- AW AUTHORIZED (2026-12-07) both builds, autonomously, with unit tests: (1) criticality split by
  channel and floodplain; (2) a network bankfull start (bankfull discharge solved with backwater;
  bank heights set from it). FOUND before building (1) (mine;
  docs/analysis-subsection-criticality/): the false critical reading comes from the divided-channel
  method's INSTANTANEOUS REDISTRIBUTION of discharge to the floodplain with stage; EVERY
  single-equation velocity head inherits it (energy-flux weighted: -0.12 at the Beaver node; the
  channel's own head also goes negative for valleys over about 5 channel widths at Froude 0.9, over
  33 at 0.6, over 300 at 0.3); only the derivative with each part's discharge HELD stays positive
  (= 1 - Fr_bf^2). So the principled form carries the channel-floodplain split as a STATE (two
  flows sharing a water surface, each with its own energy equation, plus a lateral exchange): an
  extra unknown per node. Put to AW as a choice with its cost before building.
  AW: wait for the literature report for the two-flow form; meanwhile split the Froude numbers.
  BUILT: criticality per part (`_froude_parts`; the flag, warnings, solve_flow outputs
  froude_channel, froude_floodplain, froude = the greater); energy equation UNCHANGED; suite 682
  passed; tests/test_subsection_criticality.py (bank-top node flagged by the old criterion, shown to
  fail with it; a round-off bug of mine in the floodplain discharge, caught by 4 suite tests, fixed,
  with a test shown to bite). Beaver junction rerun: no node supercritical; node 9 Froude 0.41.
  LITERATURE IN (docs/analysis-subsection-criticality/LITERATURE.md; the agent's readings, key
  papers paywalled, read via a course chapter and theses): a subcritical channel and floodplain that
  together read as critical has NO experimental support (artifact of lumping and of the DCM's
  instantaneous redistribution); real compound critical flow in flumes is a floodplain that is
  itself supercritical. HEC-RAS and MASCARET lump; only the Independent Subsections Method (Proust
  et al. 2009) carries one equation and Froude number per part. Its recommendation: unknowns Z and
  Q_c per node, two energy equations per reach sharing Z, a dissipative exchange loss (EDM, psi_t
  0.16, proposal), onset handled by weighting the floodplain equation by A_f or ramping to the DCM
  split. Its own untested check: a MOMENTUM-CONSERVING spill (donor velocity) brings a critical point
  back at about 1 cm over the banks; a dissipative exchange does not. AW TO CHOOSE: the exchange
  closure, psi_t, the onset treatment; then whether to build the two-flow form.
  AW (2026-12-07): "Double check your thoughts about floodplain versus channel as your reference.
  Then move forward." Checked: the state is the FLOODPLAIN'S SHARE phi = Q_f / Q (steady flow: Q
  known, the split one degree of freedom; phi resolves the vanishing floodplain flow at the onset
  without subtraction; the channel share never vanishes). OUT: Opus agent a9dfad5e169ba9443 building
  it in worktree ~/models/FluvTree-two-flow, branch feature/two-flow (option flow_parts="two"; two
  energy rows per reach sharing one water surface, each part's own velocity head and friction slope;
  DISSIPATIVE transfer (no exchange term); floodplain row in conveyance form so it vanishes smoothly
  when dry; stage 1 flow alone, stage 2 the coupled bed system; docs/analysis-two-flow/NOTES.md).
- PUSHED again (2026-12-07, AW: "push all"): feature/dynamic-width to origin at b2e6562. Not pushed:
  the agents' in-progress branches (feature/bankfull-start, feature/two-flow), local backup branches.
- AW's answers to the three-level questions are at the end of the design note (belt width a closure
  from discharge, stress and transport; load on the belt where it can carry it; fast exchange:
  constant with the depth term, or rising with aggradation: open; stiffness: to be measured).
- ALSO OUT: Opus agent aa07860b147dc6bba, `docs/analysis-flume-regime/NOTES.md` (AW authorized: the
  Johannot and Recking gravel flume, about 0.6 GB to the external drive: transport stage and Froude
  of its threads, and whether they migrate or fill and avulse).
- BANKFULL START IN (agent; branch feature/bankfull-start, c600667, NOT merged; its NOTES in
  ~/models/FluvTree-bankfull-start/docs/analysis-bankfull-start/): initial_channel="bankfull" works
  as defined (water at bank top everywhere, |h - H| <= 2.2e-16 m; default bit-identical; 693 passed),
  BUT bank heights ALTERNATE node to node (inherent to the standard step at psi = 1/2: amplification
  factor never below one; Beaver-like creek 0.357, 0.571, 0.327, 0.719, 0.285 m) and the Whitewater
  reruns got WORSE (Elba up and down fail at 20 yr; held 200 yr with the normal start). Its options
  for AW: psi = 1 for the start; the centered energy form for the start only; the fitted weight; and
  what to do at a drowned outlet. NOT merged pending AW.
- AVULSION-RESET TEST (AW: "run your test"; ba6168c): the reset as a lagged rate does NOT carry the
  cobble case at Xi 0.1 (stalls at 0.07 yr against 0.76 yr without it); Xi 0.3 alone does.
- FLUME REGIME IN (`docs/analysis-flume-regime/NOTES.md`; agent; data 565 MB on the external drive):
  the Grenoble gravel braided flume (run UC1_C1_SF_02, small flood, no feed) has threads NEAR
  THRESHOLD (Shields 0.5 to 1.1 of critical at mean depth, 1.1 to 2.0 at the thalweg) and NEAR
  CRITICAL (Froude 0.6 to 1.1), turbulent (Re 1,700 to 3,000); threads persist (65 to 74 % survive
  each hour, shift 0.07 widths per hour) and partly fill before ending (median 0.38 of relief): more
  like the field than the sand flume. Turbulence and stage change together, so it cannot separate
  them. Caveat: DEMs tilted against each other by up to 10 mm.
- TWO-FLOW MERGED (agent's build, flow_parts="two", off by default; merge after 1af1903; suite 708
  passed on the merge; backup ref backup/before-two-flow-merge). Unknowns per node h and sigma =
  Q_f / K_f (signed root of the floodplain's friction slope; phi had a double root when dry: the
  agent's proposal); split condition at the heads, relaxes downstream; floodplain friction weight
  mirrored (1 - psi); no-channel cells two parts at one depth. Flow alone: removes the false control
  at bank top (falling banks: 18 of 18 converge without the floor; divided method fails 3 of 18);
  depths equal the divided method's to round-off away from the onset. In evolve: not yet better
  (fifth step and cobble: REAL supercritical sheet flow, both methods stall; Elba matches then slower;
  Beaver 5 clean years then a stall in step 6, undiagnosed); 2 to 7 times slower on hard steps. NOT
  supported with it: the floor, junction="level", scaled hydraulics, the fitted weight in evolve.
  Its proposals for AW: a floor per part for real supercritical flow; diagnose the Beaver stall; a
  friction weight fitted to the split's relaxation length.
- FLOODPLAIN RELIEF (AW, 2026-12-07: "Attempt to return the floodplain relief option. Note where it
  causes errors and why"). RECORDED (mine, from the records): `_faces` raises NotImplementedError for
  relief under the default face rule "law", so relief cannot evolve at all now; two-flow refuses it;
  scaled hydraulics fall back to plain; the starting channel ignores relief (starts at 0.99 of the
  bank threshold, narrowing only); reliefs 0.03 m (stall near 100 yr) and 0.3 m (banks to about 5 m,
  fail within 20 yr) failed; 0.2 m flickering cells; what failed on 2026-12-04 ("this caused errors")
  is NOT stated. OUT: Opus agent a2654464c742aa326 in worktree ~/models/FluvTree-relief, branch
  feature/floodplain-relief (docs/analysis-floodplain-relief/NOTES.md).
- STABILITY FLOOR PER PART (AW, 2026-12-07: "Try splitting the stability floor"). OUT: Opus agent
  a64d9ca79a5f1bd48 in worktree ~/models/FluvTree-floor-parts, branch feature/floor-per-part
  (each part's energy row under flow_parts="two" gets its own floor from its own stability quantity,
  part's discharge held; anchored as the divided floor; docs/analysis-floor-per-part/NOTES.md).
  Both it and the relief agent edit evolving_channel.py: merge one after the other.
- SPLIT RELAXATION LENGTH (2026-12-07, mine, NOT checked against the code): linearizing the two
  energy rows, lambda = [phi Fr_c^2 h_c + (1 - phi) Fr_f^2 h_f] / (2 S), decaying downstream (0.1 m at
  the Beaver bank top; the two-flow agent's 24 m was on F_backwater, deep overbank: a different case).
  AW: "Attempt it with the derived relaxation length. Use a light Y test at a tributary junction."
  OUT: Opus agent ab1d3df69c66edde9, worktree ~/models/FluvTree-split-weight, branch
  feature/split-weight (verify lambda; split friction weight psi(L / lambda); light Y test;
  docs/analysis-split-weight/NOTES.md). THREE AGENTS NOW EDIT evolving_channel.py (relief, floor per
  part, split weight): merge one at a time, suite after each.
- RELIEF MERGED (4edc9bc; suite 724 passed on the merge; agent's build, private, off by default,
  relief 0 bit-identical). It runs again through the default face, the start (now at the width law's
  balance), the scaled form and the two flows; a quadrature over the wet bands only. Gravel run 300 yr
  at every relief 0 to 0.3 m. Beaver junction: relief 0.02 to 0.1 m REMOVES the bank-top false control
  in the divided method. Still failing: F_jump, 10-m nodes, floor on, relief 0.25 to 0.3 m (the floor's
  anchor passes carry a disturbance upstream). "This caused errors" (2026-12-04): most likely the
  2026-11-29 runs; certain since 2026-12-03 (face rule "law" refused relief). DECISIONS FOR AW: shape
  (even spread built); size in meters or as a fraction of bank height (a fraction keeps the bands
  above the bed); make it public as floodplain_relief; the F_jump anchor iteration.
- FROM THE BEDROCK SESSION (AW's word): docs/DESIGN-coupled-implicit-engine.md merged (e199707; a
  PROPOSAL, nothing built; seven decisions for AW) and docs/NOTE-gabel2024-bedrock-incision.md
  cherry-picked (7f9d8b7).
- SPLIT WEIGHT MERGED (e2b33bf; suite 736 passed; agent's build; class attribute
  s.split_weight = "fitted", off by default). lambda formula right in form, 0.2 to 6 % short of the
  exact eigenvalue (depth held); at the equal-slope split lambda = [phi (K_c/A_c)^2 + (1-phi)(K_f/A_f)^2]
  / (2 g). The 24 m was F_backwater's upper reach (0.338 m over the banks). With the weight the split
  decays without alternating (ratio 0.0004 to 0.014 against -0.41 to -0.77); Beaver Y at base level
  +1 m: no upstream-running channel discharge, creek water surface within 5.7 mm of the divided
  method (101 mm without). Creek depth alternation comes from the DEPTH weight 1/2, not the split.
  Open: two-flow stalls in evolve at base level +0.5 m; the fitted depth weight not in two-flow
  evolve.
- RELIEF HISTORY (AW, 2026-12-07: relief "started to cause problems when the channel aggraded to a
  level comparable to that of the relief"; reducing relief with channel depth helps numerically but
  is not physical; "the essential piece of information to know before we consider implementing it
  further"). OUT: Opus agent af91bb9887cbaefcd reading past session transcripts and records;
  docs/analysis-floodplain-relief/HISTORY.md. F_jump (today's remaining relief failure) is a
  synthetic fixed-channel test case, not Beaver.
  HISTORY IN (agent; docs/analysis-floodplain-relief/HISTORY.md): AW's mechanism IS recorded
  (2026-11-29): gravel filling run, s 0.1 m: the head channel stalled with its bank at about s/2,
  0.78 to 0.93 of the water over the floodplain, narrowed 85.65 to 8.93 m, then failed solves and
  swinging widths. Hypothesis (untested): relief gives the floodplain a steeply larger share of
  transport when the channel is shallow (share 0.40 with s 0.1 against 0.11 without, at a 0.10 m
  bank), so the floodplain aggrades as fast as the bed and the bank stops falling. AW then: "The
  failure occurs when the channel depth becomes lower than the floodplain relief ... half the
  floodplain relief ... it should actually be acting just like floodplain". Tried: erase at H <= s
  (switch, rejected); a blend on the bank laws (slower everywhere, banks grew; reversed); removal at
  equal load (slower). Today's instant-bank run at s 0.2 m shows the same stalled bank (0.145 to
  0.155 m) for 155 yr. F_jump: synthetic, the floor's anchor iteration, not aggradation.
  OUT: Opus agent a4c71e9119cafd412 building (2) in worktree ~/models/FluvTree-bankfull-start,
  branch feature/bankfull-start (option initial_channel="bankfull", tests, Whitewater reruns;
  docs/analysis-bankfull-start/NOTES.md). Opus agent a3ca2f5949f439397 on the compound-channel
  criticality literature (docs/analysis-subsection-criticality/LITERATURE.md in this tree).
- AW (2026-12-07): the two-flow stall at a raised base level "is a morphodynamics problem and not a
  flow solver problem. Let's solve the flow problems now and then move to morphodynamics next."
  (Diagnosis so far: docs/analysis-two-flow-stall/NOTES.md: the creek's head fills under both methods,
  faster under two flows; the stall at a 1-mm bank.) FLOW ITEMS OPEN: the per-part floor (agent out);
  the fitted depth weight in two flows (agent out, proposal); the bankfull start's alternation (waits
  on the depth weight); two flows with junction="level" and with the scaled form (not supported); the
  F_jump case's floor-anchor iteration; relief's shape and size (AW).
  AW: "Agreed. Go." on two flows with junction="level" and the scaled form: OUT Opus agent
  a287743d48bb869bf, worktree ~/models/FluvTree-two-flow-level, branch feature/two-flow-level-scaled
  (per-part Froude fade at the level junction and base level; docs/analysis-two-flow-level-scaled/).
  THREE AGENTS OUT on evolving_channel.py: floor per part, depth weight (proposal), level+scaled.
- THE MISSISSIPPI SESSION'S WORK NOT YET HERE (read 2026-12-07; AW: "much of that work may be
  performed in parallel ... since it touches different parts of the code"): feature/valley-wall-width
  (frozen ~/models/FluvTree; 19 commits; DiffusionSolver width modes "valley"/"capped", the
  valley-wall Engelund-Hansen flux, a non-erodible floor z_floor with an active set, the tapered floor
  floor_scale with cover g = 1 - exp(-h/H), no transport up an adverse slope, tests; 11 files, 1,143
  lines; its HANDOFF-valley-network-floor-backwater.md) and feature/erodible-floor (the same plus the
  stream-power and Gabel commits already here). Its open asks: vectorize DiffusionSolver's face
  assembly (70 s per 1,000 yr on 1,600 faces); one floor mechanism (the taper) and its H; per-head
  supply (DONE here: set_Q_s_0(head=)); backwater in the diffusion solver (the evolving channel has it);
  Picard divergence at a hanging junction; BDF2 not bound-preserving at the floor; BDF2 budget error
  1.1e-3 against Euler 7e-13. These touch diffusion.py and closures, NOT evolving_channel.py.
- WAITING ON AW: (1) the four open questions of the three-level draft; (2) which open dataset to
  download, if any (`docs/analysis-aggradation-observations/BRAIDED-DATA.md`: Trento 2.6 MB, Savi
  NC2 767 MB, Johannot and Recking first look 0.57 GB); (3) the Tofelde laser scans of an
  EQUILIBRIUM state (deposit host down; `docs/analysis-tofelde-2019/scan_geometry.py <DEM>` is ready).
- NOT TO BE REOPENED WITHOUT HIM: the static-width limits (a held channel that fills is an error;
  the supercritical-tributary warning).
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
