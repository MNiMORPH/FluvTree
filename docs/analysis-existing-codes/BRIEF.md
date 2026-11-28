# Brief for the survey of existing codes (2026-11-28, at Andy Wickert's request)

FluvTree (Python, GPL-3.0-or-later; this repository, `~/models/FluvTree-backwater`, branch
`feature/dynamic-width`) evolves river long profiles on networks. We are building, largely from scratch, a
one-dimensional model with: steady gradually varied flow (step backwater, energy equation) on a channel with a
floodplain (divided-channel conveyance, Manning); bed-material transport (Meyer-Peter and Mueller / Wong and
Parker for gravel, Engelund and Hansen for sand); two sediment stores per cell (channel bed and floodplain) with
an exchange between them; a channel width that evolves by bank erosion and bank deposition; implicit time
stepping (backward Euler, Newton) of flow and bed together. Read `docs/FRAME.md`, the module docstring of
`src/fluvtree/solvers/evolving_channel.py`, `src/fluvtree/hydraulics.py`, and
`docs/analysis-centered-slope/README.md` before you start, so that you know what we have.

Andy's question: "one of the benefits of the scientific community is using others' code"; "I would like to know
whether they've already solved some of the problems that we're facing, and or whether we could directly include
their code." Other codes can serve as a dependency, as a source to adapt, or as an independent check.

## Problems we are facing (report how each code handles every one that applies)

1. Where the friction (energy) slope lives in the discretization. State at cell centers, sediment flux at faces.
   Friction slope of a reach as the mean of its two sections gave a grid-scale (odd-even, wide-narrow) mode that
   nothing resisted; from the upstream section alone it was stable but one-sided and inaccurate; now it is the
   drop of the energy line between centers (faces) and across two cells (centers), which leaves a small
   alternation of channel width from cell to cell. How do others average friction slope or conveyance between
   sections (HEC-RAS offers several), stagger their grids, and suppress odd-even modes?
2. Flow depth and transport capacity at a face between unlike sections (a sheet flow beside a channel).
3. Sediment partition between channel and floodplain when water moves overbank or returns; overbank deposition.
4. A channel that fills completely, or widens to its valley walls; minimum channel depth.
5. Evolving channel width: bank erosion and accretion laws in a 1-D model.
6. Upstream sediment boundary condition (ghost node, equilibrium load, imposed load) and downstream (Dirichlet
   bed or water level, normal depth).
7. Confluences in the flow solver (energy versus momentum junctions) and in the sediment balance.
8. Coupling of flow and bed: coupled or split, implicit or explicit, quasi-steady flow, time-step control.
9. Run speed: what makes their 1-D morphodynamic runs fast.
10. Supercritical and transcritical flow, hydraulic jumps (ours is subcritical only).

## What to return

For each code: name, maintainer, URL, language, license and whether it is compatible with GPL-3.0-or-later, whether
it is open source, whether it is alive (last release or commit), how it installs (pip, conda, compiled), whether
it has a Python interface; what it solves; how it handles each problem above that applies, with the page of the
manual or the file and function of the source where you read it; and your recommendation: dependency, source to
adapt, independent check, or none, with the reason. Where the code is open source, read the source for the items
above, not only the manual.

## Rules (these are Andy's standing rules; follow them exactly)

- Create your report file at once, with `STATUS: IN PROGRESS` as its first line. Append each confirmed finding the
  moment you have it. Keep a section "Sources checked" in which every source you open is logged, dead ends
  included, so that a restart can skip them. Change the first line to `STATUS: COMPLETE` when you finish. Nothing
  you find may live only in your context.
- Do not invent. Every claim about a code carries its source (URL and page or section, or file and line). A claim
  you could not verify is marked UNVERIFIED. Quote equations and key sentences exactly when they bear on items
  1 to 5. If a manual could not be obtained, say so.
- Write only inside `~/models/FluvTree-backwater/docs/analysis-existing-codes/`. Do not edit any other file in
  the repository, do not run git commands that change anything, do not install packages into the system or
  conda environments (a throwaway virtual environment or clone in your scratch space is fine).
- American English. No em-dashes. Plain prose and tables. People whose pronouns you do not know are "they".
- Your final message to me: the path of your report and a summary of at most 300 words, findings first.
