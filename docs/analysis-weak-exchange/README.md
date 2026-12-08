# Weak exchange: where the evolving-channel solver fails, and why

2026-11-27. Diagnosis only; the solver in the tree is unchanged (commit 67934fd for the code). Scripts here import
the solver and the test river of `tests/test_evolving_channel.py` (gravel, D = 30 mm, Q = 100 m3/s, B = 500 m,
S = 0.005, 100 cells of 1 km). `trace.py` counts every Newton solve of a run; `sweep.py` runs 8 steps of 250 yr over
exchange strength and supply; `iter.py` prints the residual history of one step by equation and node.

## Where it fails (output of `sweep.py`, and of `trace.py` for Xi = 0 and 1 over 2 steps)

| supply / equilibrium | Xi that run (every step converges at 250 yr) | Xi that never converge |
|---|---|---|
| 0.2 (incision) | 0.3, 0.1, 0.03, 0.01, 0.003, 0.001 | none |
| 0.5 (incision) | 1, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 0 | none |
| 2 (aggradation) | 1, 0.3, 0.1, 0.03 | 0.01, 0.003, 0.001, 0 |
| 5 (aggradation) | 0.3, 0.1, 0.03 run 3 steps and then stop at the refusal "a channel as wide as its valley" | 0.01, 0.003, 0.001 |

So weak exchange as such is not the failure. Incision runs at any Xi, zero included: the channel cuts down alone and
the floodplain is left (bank height up to 59.756 times the flow depth after 500 yr at Xi = 0, supply halved).
Aggradation runs where the exchange keeps up with the deposit. It fails where the channel fills.

## Why (output of `iter.py`, Xi = 0, supply doubled)

- The failure is in the first step, at every step length down to 0.06 yr.
- The residual that does not fall is the bed-material balance of the head cell (0.082 m of valley-mean elevation in
  0.1 yr). Its channel holds about 61,000 m3 and the excess supply is about 41,000 m3 per 0.1 yr (my arithmetic
  from that residual), so the head channel fills in a fraction of a year.
- A channel that fills loses capacity as it fills: the Newton step asks for a rise of 0.42 m in a channel 0.588 m
  deep, the flow spills over a floodplain 400 m wide, the channel carries less, and the residual rises along the
  step. The line search takes 3 % of the step, then 0.1 %, and stalls. This is the positive feedback that design
  hole 7 named.
- The end state is a channel filled to its banks, H = 0. The system has no equation for that state: the bound
  H >= 0 is applied only after a step (`_finish_step`), not in the solve.

## What was tried (kept in `fillmove.patch`, and in `git stash` on this branch; not in the tree)

1. The bound in the system as a complementarity: the floodplain equation becomes min(H, F) = 0, with F the
   floodplain's own balance. Whole-cell conservation is untouched, so what the channel cannot hold goes to the
   floodplain. Alone it changes nothing (output identical to the last digit), because the iteration stalls before
   any cell reaches H = 0.
2. With it, a move in the Newton iteration that sets a stalled, filling cell to its filled state and goes on. Steps
   of 0.1 and 10 yr then complete (with halving, down to 0.02 yr); steps of 250 yr do not, a width of zero appears,
   and the Xi = 1 case, which ran clean, now halves a step. Not good enough to keep.

## The question this raises

A filled cell is the state that `DESIGN-evolving-channel.md` hole 8 describes: no channel, valley-wide shallow flow,
below the threshold of motion for gravel, a surface that steepens until it moves and then cuts a new channel. That
is the parked channel-inception work. Aggradation at weak exchange leads straight into it, so the bottom row of the
grid cannot be finished for aggradation without deciding what a filled cell does.

## Correction, 2026-11-27: the channel does close, at short steps

`approach.py`, `approach_output.txt`. With steps of 0.02 yr (supply doubled, Xi = 0.01 and 0), the solver as
committed fills the head cell in finite time and every step converges, the crossing step included: bank height
0.58806, 0.43123, 0.26233, 0.11932, 0.00000 m at 0, 0.02, 0.04, 0.06, 0.08 yr (Xi = 0.01). There is no tapering
approach. The sweep above asked for 250-yr steps, and the step halving stops at twelve halvings (about 0.06 yr),
about the time the whole closure takes; so "never converges" there means "not at steps that span the closure",
not "cannot close".

`approach2.py`, `approach2_output.txt` (first part only; the step-length sweep in it was not run). After the head
cell closes the run goes on for nine more steps of 0.02 yr at four iterations each, with the head cell closed and
the bank height of the next cell growing against its flow depth (2.3130 at 0.26 yr). The step to 0.28 yr did not
finish within the time allowed. Its cause is not found.

Open: what fails at 0.28 yr; how long a step can be; whether short steps can be confined to the time a cell is
closing.
