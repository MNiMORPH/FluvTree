# PROPOSAL: discharge and sediment supply read from the network at every step

Written 2026-12-05 for AW's approval, as the brief for an Opus agent. Nothing
here is built. Background: `docs/FRAME.md`, top section (search "discharge").

## What it would do

1. **Discharge and valley width at every step.** All three solvers
   (finite-volume, diffusion, evolving channel) read the segment fields `Q` and
   `B` before each step and rebuild what they derive from them (the discharge
   at each face, which faces are dry, shares at junctions) where either has
   changed. A change is a step change at a step boundary; within a step, and
   its sub-steps, discharge is held.
2. **Sediment supply as a field of each head.** A head carries either a supply
   `Q_s_0` [m3/s] or a slope `S0`, and says which. `net.set_Q_s_0(value,
   head=None)` writes the supply (one head, or all); the supply given for the
   whole network, as now, stays as shorthand for "every head". A process
   method `set_supply_from_slope(S0, head=None)` converts a slope to a supply
   once, under normal flow at the head's present discharge, and writes it:
   GRLP's equivalence kept as an input convenience. Read at every step.
3. **A dry branch is frozen.** In the evolving channel, nodes with no
   discharge keep their state for that step and take no part in the solve
   (the finite-volume solver already does this). A dry tributary adds nothing
   at its junction. A branch may dry and rewet between steps. Water flowing
   into a dry branch below it remains an error, with a message that says so.
4. **Continuity is checked, not enforced.** Where the discharge below a
   junction differs from the sum above it by more than a part in a million, a
   warning names the junction once per run.

## Rules for the agent

- Works in `~/models/FluvTree-backwater`, local granular commits with the
  session's trailers, never pushes; the full suite passes at every commit.
- State on the network, model choices as constructor arguments, no new
  private switches, no new refusal rules beyond the one error in item 3.
- Present results unchanged where discharge does not change: every existing
  test passes untouched.

## Checks it must report

- A discharge doubled between two steps, in each solver: the bed responds;
  for the evolving channel, the run matches a second solver that takes up the
  same state (`resume=True`) with the new discharge already in place.
- Supply: held supply against held slope when discharge doubles (the two give
  different beds, each as its definition says); `set_supply_from_slope`
  against the transport law evaluated by hand.
- A tributary switched off and on again: its bed does not move while dry, the
  trunk carries on, sediment is conserved.
- Each new test shown to fail without its change.

## Not in it

Flow-duration curves; daily hydrographs beyond what item 1 already allows;
junction rules; the outlet; anything in the cleanup list.

## For AW to settle (my proposals in brackets)

- The name of the supply field [`Q_s_0` on each head node, as the network
  already calls it].
- Where both a supply and a slope are given at a head [the supply is used and
  a warning says so; today it is used silently].
- The continuity tolerance [a part in a million, as a warning].
