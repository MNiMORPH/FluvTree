# PROPOSAL: discharge and sediment supply read from the network at every step

Written 2026-12-05 as the brief for an Opus agent. APPROVED by AW the same day
("Agree with the build"), with his changes worked in below. Background: `docs/FRAME.md`, top section (search "discharge").

## What it would do

1. **Discharge and valley width at every step.** All three solvers
   (finite-volume, diffusion, evolving channel) read the segment fields `Q` and
   `B` before each step and rebuild what they derive from them (the discharge
   at each face, which faces are dry, shares at junctions) where either has
   changed. A change is a step change at a step boundary; within a step, and
   its sub-steps, discharge is held. The step after a change starts from the
   bed as it stands and evolves it from there (AW); nothing is set up anew.
2. **Sediment supply as a field of each head.** A head carries either a supply
   `Q_s_0` [m3/s] or a slope `S0`, and says which. `net.set_Q_s_0(value,
   head=None)` writes the supply (one head, or all); the supply given for the
   whole network, as now, stays as shorthand for "every head". A process
   method `set_supply_from_slope(S0, head=None)` converts a slope to a supply
   once, under normal flow at the head's present discharge, and writes it:
   GRLP's equivalence kept as an input convenience. Read at every step.
3. **No flow, no change, as an outcome and not as a rule** (AW: "this should
   not be a binary rule but simply an obvious outcome of no flow"). Where the
   discharge is zero the equations themselves give no transport and no change
   of the bed or the banks; there is no switch, no flag, and no stored state
   that says a branch is off. What is dry is read from `Q` at that step. The
   work is in the evolving channel, which today refuses a node with no
   discharge because its section divides by the depth: its section, its flow
   equation and its faces are to be written so that they hold in the limit
   Q -> 0, and the result at a very small discharge passes over smoothly to
   the result at none. Depth zero and the water surface at the bed where dry.
   Water flowing into a dry reach below it is not a state of steady flow and
   remains an error that says so.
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
- A tributary with no discharge for some steps, then with discharge again:
  its bed does not move while it has none, the trunk carries on, sediment is
  conserved; and the same run at a discharge of 1e-9 of the trunk's gives the
  same beds to a small tolerance (the limit is smooth, so no rule is at work).
- Each new test shown to fail without its change.

## Other jobs, not this one

Flow-duration curves and daily hydrographs; the junction rules; the outlet;
the cleanup list. Each is its own piece of work.

## Settled by AW (2026-12-05)

- The supply field is `Q_s_0`, on each head node. GRLP's free passage between
  a supply and a head slope is given up; `set_supply_from_slope` is what is
  left of it, as a conversion at input.
- A head with both a supply and a slope is overconstrained. The supply is
  used and a strong warning says so (its own warning class, raised at every
  binding, naming the head). AW "would consider erroring out": if the warning
  proves easy to miss, it becomes an error. The network builder is to take
  either one, and the tests' builders are to give only one, so that the suite
  runs without this warning.
- Continuity at a junction: a relative difference above 1e-12, just above
  what rounding of a sum gives.
