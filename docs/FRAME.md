# FRAME: where the FluvTree width, backwater and evolving-channel work stands

Written 2026-11-27 before a context compaction. Read this first, then verify every structural fact below with git
before acting. Roles and next actions, not a results log.

## Why this work exists

AW wants FluvTree to (1) honor valley walls for any river type, (2) compute backwater, and (3) let the channel
evolve inside its valley, so that lakes and backwaters fill realistically, while returning to GRLP wherever GRLP's
assumptions hold. The physics stays in the closures; general code owns geometry and numerics. AW's research runs
(MississippiTerraces) will move to this once it surpasses the frozen sand branch.

**Map of what is core and what is parked (proposal for AW, 2026-11-27): `docs/OVERVIEW-back-to-basics.md`.** Three
levels: GRLP; GRLP with backwater; channel and floodplain with `Xi`. Width at equilibrium in all three; width
dynamics and channel inception parked.

**Final build plan (2026-11-27; building starts on AW's word, not before): `docs/PLAN-dynamic-width-build.md`.**
Stages 0 to 6, the tests of each, the risks, and the decisions D1 to D5. Nothing in it is built. The "Next actions"
list below predates it; the plan supersedes that list.

**State of the build, 2026-11-27.** Branch `feature/dynamic-width` (on `feature/evolving-channel`), local only.
Stage 0 closed (guard test, now strict; known-error note on GRLP or SRLP with a backwater). **Stage 1 closed:** the
channel width is a fourth unknown per cell in `EvolvingChannelSolver(network, closure, Xi, k_w, k_n=None, ...)`,
with `critical_bank_stress()` on the closures; the initial channel is at the width law's own equilibrium and a
start with none is refused (`analysis-stage1-width-state/`). AW, 2026-11-27: Diamond Fork's `k_E` does not
constrain widening; the `k_n = 8 Xi` default stands. **Stage 2 run, not closed** (`analysis-stage2-benchmark/`; `tests/test_dynamic_against_base.py`; suite 212
passed): steady states of both rivers match an independent calculation to 1e-9 and close on the base models as
`k_w` grows; gravel transients are within 1.04 m of the finite-volume base model over 90 m. **The sand defect, diagnosed
2026-11-27** (`analysis-stage2-benchmark/README.md`): (1) fast banks made the width equation a constraint that
Newton's steps left; fixed at db1a23d by solving each cell's width equation exactly at every trial state and
eliminating it from the Newton system (`_width`, `_reduced`; sand at 250-yr steps: 31 of 70 solves failed before,
0 of 8 now); (2) with supply doubled the head channel fills within years (fails at 1 to 25-yr steps; converges at
50 yr and more, at 0.1 yr, with Xi >= 3, or with cells of 10 km and more): the closing channel of stage 3, met at
Xi = 1 because the exchange per cell scales with cell length over channel width. The filling is in the equations (two step lengths agree; with fast
banks a rise of the bed widens the channel and the eroded banks return about what the rise stored, so the solver's
first short-step correction for a surplus lowers the bed: `storage_sign_output.txt`). The reopening is not shown. Suite: 215 passed. **Stage 2 closed. The account of it for a reader, and the order of work of stage 3: `docs/NOTE-filling-channel.md`.
Next action: on AW's word, stage 3 beginning with the short check of that note's Sect. 8. Open with AW: D3; D1.**
AW's rulings on stage 1's choices
(2026-11-27): (1) the refusal when the width law has no equilibrium: agreed, and the message must say what `k_w` or
`k_n` would work (done, ac59b39; the limit is a channel narrower than 2:1, my proposal); (2) widening and narrowing
only for the fraction of time the flow runs: "yes, absolutely"; intermittency should in truth depend on hydraulic
geometry, and a full daily hydrograph is a possible later step; (3) "We can never have channels shallower than 1
grain depth"; no channel at all is, he believes, not an option, and the one-grain channel is the minimum; (4) the
scaling of the width residual: explained to him, not ruled on.
Old analysis scripts (`analysis-weak-exchange/*.py`) use the solver's earlier signature and need `k_w` to run.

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
