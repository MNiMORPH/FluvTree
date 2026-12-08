# Note: the self-formed river is always at bank-full stage

Status: **an assumption to revisit later** (AW, 2026-11-26). Not scheduled.

## The assumption

For the self-formed river, FluvTree (as GRLP and SRLP) assumes one channel-forming discharge at which the channel is
at bank-full stage, acting for a fraction of the time, the intermittency `I`. At that stage the channel has the
width that holds its banks at their threshold. Smaller flows are taken to move no bed material.

## What follows from it

- **A self-formed gravel-bed river never stops transporting.** Its width follows the discharge and the slope so
  that the bed stays at `(1 + epsilon)` times the threshold of motion. Given no sediment supply it narrows and keeps
  moving gravel, and its slope falls towards zero. This was seen while testing the finite-volume solver
  (`tests/test_finite_volume_solver.py`), and AW's reading is that the bank-full assumption is the answer: the
  model's channel is by construction always the channel that is just able to move its bed.
- A channel of **engineered width** has no such freedom, and stops at the threshold slope of Wickert and Schildgen
  (2019), Eq. 42.
- A **wall-bound** flow is not at a self-formed bank-full stage. Its sediment discharge rises faster than linearly
  with water discharge (`Q**1.7` for sand), so one discharge and one intermittency no longer stand for the range of
  flows: the mean flow and a flood carry different loads. A sum over discharge classes (a flow-duration curve) is
  the consistent forcing there. The frozen branch's handoff raised the same point.

## To revisit

- Whether the channel-forming discharge and the intermittency should give way to a distribution of flows, at least
  for wall-bound and engineered reaches.
- The competence limit of the self-formed channel, which the hydraulic-radius correction supplies
  (`ENHANCEMENT-hydraulic-radius.md`): with it, the self-formed gravel-bed river does stop, at a discharge floor.
- Under backwater (project 2 of `DESIGN-general-width.md`) the stage is computed and not assumed, which is the
  natural moment to reopen this.
