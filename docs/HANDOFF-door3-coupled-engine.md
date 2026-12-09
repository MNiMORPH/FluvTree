# Handoff: door 3, one implicit engine for any combination of rules

Written 2026-12-08, at the close of the flow and morphodynamics work tagged v0.1.0. Read this first when door 3 opens.

## The goal (AW, 2026-12-08)

"I want the SRLP, GRLP, Stream Power, and Fixed Bedrock options to all be able to work together in a single solver, in
any combination, to the point that I can produce runs on the Whitewater River valley to demonstrate FluvTree."

Only after that does the work go back to backwater hydraulics and dynamic channel adjustment.

## The design

`docs/DESIGN-coupled-implicit-engine.md` (a proposal, nothing built). In short:

- state as a list of fields on every node;
- rules as residual terms (face fluxes, local rates, smooth limit rows);
- Newton's method on all fields at once, sparse LU, block-tridiagonal along reaches;
- Jacobians by colored finite differences (automatic differentiation possible later);
- every rule smooth: no hard max() at a threshold.

Its "Staged plan" starts with bedrock under alluvium in `FiniteVolumeSolver`, checked against the fastscapelib
Whitewater V2 profile (objective 2.711454 m; MississippiBedrockTopography
`scripts/72_whitewater_profile_fluvtree_check.py`). Its "Decisions for AW" (seven) are open and come back to AW first.

## What v0.1.0 gives door 3

- The relief floor is the precedent for a smooth limit row: the bank height holds H >= s through a Huber-smoothed
  min, which replaces births and erasures of channels. A fixed bedrock floor under alluvium should be written the same
  way, or with the cover ramp g(h) = 1 - exp(-h/H) of `DiffusionSolver` on `feature/valley-wall-width`.
- `EvolvingChannelSolver`'s Newton already solves several fields per node (thalweg, floodplain, depth, width) with
  backward Euler. It is the nearest working instance of the engine, but its Jacobian is written by hand.

## Known issues carried forward (in the CHANGELOG)

- The width-bed oscillation: a steady reach with fast banks grows width-bed waves (case E: 6.40 +- 13.8i /yr); parts
  must be long enough to damp it (about 0.05 yr in case E). AW's choice: a stated minimum part length, a warning below
  it, and a switch to resolve the oscillation on purpose. To build in the dynamic-channel phase.
- The two-flow double root (case C, nodes 6-7).
- The floodplain relief is not counted as sediment: a moving bank delivers H, not H + s.
- Branches kept off main: `feature/part-error` (error-controlled part length, failed its decisive test),
  `feature/bankfull-start` (to become the default after a rerun under the relief floor, when the backwater work
  reopens).

## Where to start

1. Bring the seven decisions in the design note to AW.
2. Decide where to build: `z_floor` and the cover live on `feature/valley-wall-width`, which is not in main.
3. Stage 1 (splitting, for reference), then stage 2 (two fields in `FiniteVolumeSolver`), each checked against
   something it was not fitted to.

## Decisions taken (AW, 2026-12-09)

- Physics defaults stay: incision on the surface slope; eroded rock leaves as fines ("We may eventually add eroded
  rock to the bed material, but we will not do that just yet"); one cover scale H; BDF2.
- The engine is `FiniteVolumeSolver`, gaining an optional rock surface; no new solver class for now.
- Structure, to watch as the work goes: "it might be that the solvers are actually containing relatively little
  information because they're really just containing what needs to be input to the more generalized Newton solver.
  Therefore, if they seem to be shrinking, we could consider having FluvTree be more heavily weighted with both the
  structures and the main solver, with these small functions or perhaps classes that really are just acting as front
  ends to it to help choose which process modules are active." After each stage, measure what each solver still holds
  that is not input to the Newton solve, and bring the result to AW before any restructure.
