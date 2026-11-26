# FRAME: where the FluvTree width, backwater and evolving-channel work stands

Written 2026-11-27 before a context compaction. Read this first, then verify every structural fact below with git
before acting. Roles and next actions, not a results log.

## Why this work exists

AW wants FluvTree to (1) honor valley walls for any river type, (2) compute backwater, and (3) let the channel
evolve inside its valley, so that lakes and backwaters fill realistically, while returning to GRLP wherever GRLP's
assumptions hold. The physics stays in the closures; general code owns geometry and numerics. AW's research runs
(MississippiTerraces) will move to this once it surpasses the frozen sand branch.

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
   Euler. **Works at full exchange (Xi = 1). Weak and zero exchange do not run** (steps halve without end).

## Next actions, in order

1. Make weak and zero exchange converge in `EvolvingChannelSolver` (the channel is then a narrow store, and a
   filling channel loses capacity; the bound `H >= 0`). This is hole 7 of the design. Test: Xi = 0 gives "channel
   first, then floodplain" on aggradation, and incision without the floodplain.
2. Plan step 2: a backwater with the exchange (channel fills from the head of the backwater; never narrow and deep).
3. Plan step 3: width dynamics with the widening coefficient `k_w` and the narrowing coefficient `k_n`.
4. Plan step 4: a channel forming anew at 2:1; the trigger is settled (design hole 8).
5. Confluences; the research network; then the queued projects (non-erodible bed with an exponential taper;
   BDF2 at a bound, `ISSUE-bdf2-overshoot.md`).

## In flight when this was written

- **Field database for Xi** (`docs/analysis-migration-field-data/`): the first agent's 11 rows were checked
  against their sources on 2026-11-27 (`VERIFICATION.md`, committed). A second agent was launched the same day to
  resume the search from `SOURCES.md`; its additions to `rivers.csv`, `SOURCES.md` and `REPORT.md` are
  **uncommitted and unreviewed** until checked the same way. Field Xi so far: 0.008 to 0.06 (Powder, Tanana), with
  the Sacramento anywhere from 0.024 to 0.48 on a modeled flux. Open for AW: Table 2 of the 2013 paper prints
  Xi = P/q_s with no (1 - lambda_p), against its Eq. 29.
- **Kim and Jerolmack (2008)**: read in full 2026-11-27 (appendix excepted); notes in
  `analysis-fan-literature/KIM-JEROLMACK-2008.md` and design hole 8. Its width is imposed, so it gives no trigger;
  it gives where channels start (slope maximum), how the channelized phase ends (backfilling from downstream; a
  hole in the design), and XES 05 as a free test for plan step 4.

## Decisions AW has made (do not reopen without a new reason)

Valley confinement on by default, with his warning text when off. Solver names: `DiffusionSolver` (finite
difference, GRLP/SRLP), `FiniteVolumeSolver`. Imposed width field `b_engineered`. Backwater before the non-erodible
bed. Junctions share one water surface; supercritical flow deferred. Two cases in the code: equilibrium width with
no backwater, and an evolving channel with or without backwater. Track the thalweg in the evolving case. Bed
material only; fines deferred. Backward Euler for the evolving case. `Xi` required, no default, with the table of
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
- One coefficient for narrowing and migration is not supported: Xi (0.06 to 1.02, laboratory) against OTTAR's
  k_n for gravel (3e-4 to 5e-3).
