# Design (proposal): one implicit engine for coupled processes, starting with bedrock under alluvium

Status: **PROPOSAL** (2026-12-07). Written in the Mississippi-bedrock session at AW's request, after reading Gabel,
Tucker and Campforts (2024) (`NOTE-gabel2024-bedrock-incision.md`, on `feature/erodible-floor`). Nothing here is built.
AW: "This is a large decision." The decisions it needs are listed at the end.

## The question

AW wants bedrock erosion and alluvial transport in one model, with a handoff from the alluvial model to bedrock incision
as the sediment over the rock thins. He wants the solver to stay computationally efficient, implicit and, if possible,
higher order. He then asked: "will every combination of rules require its own coupled solver?"

As FluvTree stands, it would:

- Each solver fixes both its physics and its numerics:
  - `DiffusionSolver`: one field, finite differences, Picard iteration, BDF2.
  - `AdvectionSolver` / `StreamPower`: one field, an implicit sweep, backward Euler.
  - `FiniteVolumeSolver`: one field, face fluxes, damped Newton, BDF2 on stored volume.
  - `EvolvingChannelSolver`: thalweg, floodplain, depth and width, damped Newton, backward Euler.
- Closures make the transport law interchangeable inside a solver, but not the set of processes.
- The two "doors" (`processes/rule.py`) are door 1, implicit with fixed physics (GRLP), and door 2, `Rule`, any rate
  integrated explicitly and limited by stability.
- A bedrock floor that erodes under alluvium would therefore be a fifth solver. The next coupling, fines on floodplains
  (`ENHANCEMENT-lakes-and-fine-sediment.md`), would be a sixth.

The proposal is a third door: **implicit rules.** Any set of processes is written as terms, and one implicit engine
integrates them.

## The ramp, which makes it possible

Gabel and coauthors use a bedrock exposure alpha = exp(-H/H*) and multiply transport by (1 - alpha) (their Eqs. 9-10,
after Shobe et al., 2017). `DiffusionSolver` on `feature/valley-wall-width` already does the same: `floor_scale=H`
multiplies each face's capacity by g(h) = 1 - exp(-h/H), with h the alluvium over `z_floor`. Gabel's group reached the
ramp from the physics of patchy cover, and FluvTree reached it to make the solver smooth.

Because the ramp is smooth, the system needs no switch between alluvial and bedrock nodes and no active set holding nodes
on the floor. As h goes to zero, export goes to zero linearly in h and exposure goes to one, both smoothly, so Newton's
method can solve the whole system at once. Every rule added later must keep this property: a smooth form, never a hard
max() at a threshold. The bank taper (`bank_taper_exponent`) is the precedent.

## Proposal

### State

A list of fields on every node. For the bedrock coupling these are the surface `z` and the rock `z_r`, with h = z - z_r.
Later the evolving channel's fields (thalweg, floodplain, width), a fines fraction, or a sediment thickness can join. The
engine does not know what a field means.

### Rules, as terms in each field's residual

1. **Flux terms between neighbors:** sediment across a face. These are `FiniteVolumeSolver`'s faces and junction rows as
   they are, with the closure's flux times the cover g(h) of the upstream cell.
2. **Local terms at a node,** each a rate as a function of that node's state and its receiver:
   - uplift;
   - incision of rock, for example K Q^m S^n e^(-h/H), or Gabel's plucking K I (Q/B) S^(7/6) alpha (their Eq. 15)
     and abrasion zeta (Q_s/B) alpha (Eq. 16);
   - plucked rock returned as bed material (gamma times plucking, their Eq. 20);
   - attrition (beta Q_s, their Eq. 18; FluvTree's `gravel_attrition`);
   - prescribed sources (`floodplain_source` and the others).

A rule says which field it changes and how fast. It needs no Jacobian of its own (next section).

### Engine

- **Time integration:** BDF2 on the conserved quantities, as now; or TR-BDF2, which is one-step, so a run can switch
  rules or reset without a broken history.
- **Nonlinear solve:** Newton's method on all fields at once.
- **Linear solve:** sparse LU. The Jacobian is block-tridiagonal along each reach, one block of size (number of fields)
  per node, plus the junction couplings. Ordered from the heads down, a tree makes almost no fill, so one iteration costs
  O(N) as the one-field solves do now.

### The Jacobian without hand derivatives

The network fixes which nodes can affect a node's residual: the node, its receiver, its donors and, at a junction, the
other branch. With that pattern known before the run, the Jacobian is formed by finite differences with **graph
coloring**: all columns that share no rows are perturbed together. The whole Jacobian then costs a few residual
evaluations, about three per field on a single reach and somewhat more at junctions, whatever the rules are.

`FiniteVolumeSolver` already takes its flux derivative numerically, "so that the closure needs no extra method", so this
extends a practice that is in the code. A rule in the inner loop of a fit may still supply an analytic derivative.
Automatic differentiation (JAX, for example) is the alternative, at the cost of a dependency.

## Accuracy

- **Second order in time:** BDF2 or TR-BDF2 with the coupling inside the solve, so there is no splitting error in the
  transition zone (h near H), where the processes change fastest.
- **Positivity of the alluvium:** backward Euler keeps the decay of h towards zero positive, but BDF2 does not guarantee
  it. The `feature/valley-wall-width` handoff log records a BDF2 bound violation. Options:
  - solve for a variable that cannot be negative, for example h = H ln(1 + e^phi);
  - or accept a step only with h >= 0 and retake it shorter.
- **Knickpoints in rock:** incision takes a one-sided, first-order slope to the receiver and smears a migrating
  knickpoint. A second-order slope over two receivers sharpens it, at the cost of one more band in the matrix.
- **Adaptive steps:** with an error estimate (from BDF2 against a lower-order step), steps grow to thousands of years on
  a steady bedrock profile and shrink only where a knickpoint or a pulse of sediment passes. The explicit codes are bound
  by stability:
  - Landlab's `GravelBedrockEroder` sub-steps by the time to exhaust sediment and to flatten slopes;
  - the Whitewater bedrock fits (MississippiBedrockTopography scripts/68, fastscapelib) took steps of about 340 yr at
    CFL 1.

## What it does not cover

- **The flow solve:** the step backwater with supercritical cells and junction energy rules is a different kind of
  equation. In the evolving channel it stays a sub-solve inside the residual, or its depths join the state as fields
  (they do now, in `EvolvingChannelSolver`'s Newton). This engine is about combining erosion and deposition rules, not
  about the hydraulics.
- **Hard constraints:** a non-erodible floor without the ramp needs an active set, which the ramp removes.
- **Rules that are not smooth** must be given a smooth form first.

## Staged plan

Each stage is checked against something it was not fitted to.

1. **Splitting, for reference only.** The existing alluvial solver with `z_floor` and the cover, then a rock step
   (`StreamPower` with per-node K, times exposure), in turn. This needs the alluvial solver to reset its time history
   when another process has changed `z` (a correctness fix that any coupling needs), and `DiffusionProcess` to pass
   `floor_scale` and intermittency through. It is first order in time and the reference for stage 2.
2. **Two fields in `FiniteVolumeSolver`** (z, z_r), with backward Euler, Newton and colored finite-difference Jacobians.
   Checks:
   - bare rock (h = 0 everywhere) reproduces the fastscapelib bedrock profile of the Whitewater V2 fit (objective
     2.711454 m; MississippiBedrockTopography `scripts/72_whitewater_profile_fluvtree_check.py`);
   - thick cover reproduces the one-field solver to round-off;
   - the split solution of stage 1 converges to it as the step shrinks.
3. **Second order in time** (BDF2 or TR-BDF2) with the positivity safeguard; convergence order measured.
4. **Gabel's plucking, abrasion, gamma and attrition** as local terms. Check: the single-thread steady state against
   their analytical slope (their Eq. 21), an independent prediction.
5. **Generalize:** door 3 as a public API, with the existing solvers recovered as instances in tests.

## Cost, stated before the choice

- **Stages 1-4** touch `FiniteVolumeSolver`, `DiffusionSolver` (the history reset) and `DiffusionProcess`, and add
  tests. `z_floor` and the cover live only on `feature/valley-wall-width`, which is not in `feature/dynamic-width`, so
  either they are ported or the work starts there.
- **Stage 5** is the large part. It touches every solver's public surface, `docs/DESIGN-structure-and-naming.md`, the
  README, and the golden tests (`tests/golden/`) that pin each solver's output; recovering each solver as an instance must
  reproduce those goldens. Its blast radius is the package.
- **Not doing it:** each new coupling is another solver, with its own Newton, time stepping and tests.

## Decisions for AW

1. Whether to take the third door at all, or to keep solvers per combination.
2. Where to build: on `feature/dynamic-width` (porting `z_floor` and the cover), or on `feature/valley-wall-width`.
3. The time integrator: BDF2, as now, or TR-BDF2.
4. Jacobians: colored finite differences, as proposed, or automatic differentiation.
5. Which slope drives incision under thin cover: the surface's (Gabel; Landlab) or the rock's.
6. Where eroded rock goes: gamma to bed material and the rest as fines (Gabel), or all as fines for a start.
7. H (Gabel's H*): one value, or per node.
