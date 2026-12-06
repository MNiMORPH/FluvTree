STATUS: COMPLETE

# Small discharge and sharp changes of discharge in the evolving channel: working notes

Branch `feature/small-discharge` (worktree `~/models/FluvTree-small-discharge`), from
6b1a714 of `feature/dynamic-width`. Baseline sources: `git archive 6b1a714` in the
session scratchpad (`.../scratchpad/base/src`), so that "before" runs cannot see
edits in the worktree. Every script here has its command in its docstring and its
output beside it (`*_output.txt`). Network of every script:
`zero_discharge_check.py` (copied from docs/analysis-discharge-each-step): gravel
(D 0.03 m), Xi 0.1, k_w 4.880e-4, two tributaries of 100 m3/s, 20 km each (20 nodes,
1 km apart), joining a trunk of 20 km; slope 0.005; valley 500 m; normal flow at base
level; solver defaults (no floor, no fitted weight); steps of 20 yr; tol 1e-6 m,
max_iter 50. Two steps on, then tributary 1 at f times its discharge, the trunk
carrying the sum.

## A. Diagnosis (measured before any change)

### 1. The stall after a fall of discharge (`stall_diag.py`)

A copy of the solver's `_newton` (in eta) with prints, on the first part after the
cut; outputs `stall_diag_f<f>_<start>_<part>_output.txt`.

Measured:
- Start from the depth of the last step at f = 1e-9: h / h_n = 2.51e5 at every node
  of tributary 1 (h_n the normal depth at the new discharge), Froude 6.8e-10: the
  start is a pond. At f = 1e-6: h / h_n = 3.98e3, Froude 6.8e-7.
- Part of 37.6 s (the shortest part `_march` takes, dt 2^-24), f = 1e-9: the largest
  residual is the energy row of tributary 1, node 18, 5.000 m at iteration 0 and
  4.957 m at iteration 49. Newton's full step in depth at that node is -13.5 to -15.1
  times its depth (it asks for a negative depth); the damping accepted is 9.5e-7 to
  4.9e-4. The upper seven nodes come to their normal depth (h / h_n 0.96 to 3.3);
  the lower thirteen stay at h / h_n 1.8e4 to 2.4e5, rising node by node to the
  junction. At the end the six largest rows are the energy rows of nodes 13 to 18,
  each 4.96 m.
- Whole step (20 yr), f = 1e-9 and 1e-6: the same in tributary 1, and the largest
  row is the bed balance of tributary 0's last node (16.65 m, 16.5 at the end).
- The flow alone (`_flow_only`) from the stalled state at f = 1e-9: not converged in
  40 iterations; converged in 200 (h / h_n 0.95 to 1.07).
- Start from h (Q_new / Q_old)^(3/5), f = 1e-9, whole step: h / h_n = 1.00, Froude
  0.09, no ponded node; the coupled solve still does not converge in 50 iterations
  (largest row: the bed balance of tributary 0's last node, 11.5 m to 8.5 m); the
  flow alone from that start converges in at most 40 iterations.
- f = 0.5, last depth, whole step: h / h_n 1.52 (no pond); the solve ends at
  iteration 15 with no damping that lowers the largest residual, the bed balance of
  tributary 0's last node, 14.8 m.

Interpretation (hypothesis checked against the rows above): a node left at its old
depth after its discharge falls by a factor 1e6 or more is a pond, where the friction
slope (Q / K)^2 h^(-10/3) is nothing. Its energy row is then the drop of the bed over
the reach (5 m on 1 km at 0.005) less the drop of the depth. Newton's linearization
there sees no friction and asks each node to fall by the bed's drop, far below zero;
the damping that keeps every depth positive is then about h / (15 h). Worse, the
largest residual is shared: every ponded row holds 4.96 m, and lowering one node's
depth lowers its own row and raises the row of the node above it by as much, so the
largest of the rows can fall only by what the shallowest ponded node can still give
(its own depth, spread over the rows below). The max-norm line search accepts steps of
1e-6 to 1e-4 and the solve crawls, whatever the length of the part: so `_march`
halves the part 24 times to its least length and accepts it under-converged (the
"ok False" of docs/analysis-scaled-depth/NOTES-analytical-form.md). The start is not
on a wrong root of the depth (the pond is not a root: its residual is 5 m); it is far
outside the region in which Newton's linear model of the friction holds. The
rescaled start removes the pond, and what is left (about 19 parts) is the bed's
response at the junction, which also takes 20 parts at f = 0.5, where no node ponds.

### 5. The alternation of the depth from node to node (`alternation.py`)

Flow alone on the bed after two steps, from the rescaled start, with the mean of the
two friction slopes (psi = 1/2, the default of `evolve`) and with the fitted weight
(friction_fit 10/3); output `alternation_output.txt`.

Measured (tributary 1, both hydraulics forms print the same):

    f      weight  h / h_n along the tributary       (S_i + S_i+1) / 2 S_b   r            A predicted        A measured
    1      1/2     1.0004 ... 1.0000 (smooth)         1.0003 ... 1.0000       27.7-28.3    -0.927            (no alternation)
    1e-3   1/2     0.9525 1.0609 0.9524 1.0608 ...    0.9998 / 1.0002          1.36e3-2.22e3 -0.998           -0.894 / -1.118
    1e-6   1/2     0.9499 1.0650 0.9500 1.0646 ...    1.0000 (every reach)    8.5e4-1.4e5  -0.99997         -0.890 / -1.127
    1e-9   1/2     0.9499 1.0651 0.9499 1.0646 ...    1.0000                  5.3e6-8.9e6  -1.000000        -0.890 / -1.127
    1e-3 to 1e-9  fitted  1.0001 ... 1.0000, 1.03 at the last node (junction)            A predicted -7e-5 to 0

Interpretation: the alternation is the odd-even mode of the standard step
(docs/note-stability-limit, A = (e - (1 - psi) r) / (e + psi r)). With psi = 1/2 and
cells far longer than the backwater length (r = L s, 1.4e3 to 8.9e6 here; the
backwater length h / (kappa S) falls with the depth, so r grows as Q^(-3/5)), A -> -1:
the energy equation fixes the sum of the two friction slopes of each reach (measured:
their mean equals the bed slope to 4 digits in every reach) and not each, and a
departure set at the junction is passed up the tributary undamped, alternating in
sign. It is a property of the step with psi = 1/2 on long cells, not of small
discharge as such: it appears at f = 1e-3 (12 % amplitude) and is latent at f = 1
(r = 28, A = -0.93: a departure halves in about 9 nodes). The fitted weight (psi(r)
-> 1, A -> 0) removes it (an option that exists: `friction_fit`). Nothing to build
for it in this job; the choice of the default weight is AW's.

### 3. A tributary brought back (`return_table.py`, `return_diag.py`)

Baseline (`before/return_plain_f<f>_dt<dt>_output.txt`; two steps on, two at f, then
back to 1 for one step):

    form plain  f 0.5    dt    1 yr  converged True  parts  13  fail  14  iters   706  smallest part 9.84e+05 s
    form plain  f 0.5    dt   20 yr  converged True  parts  45  fail  41  iters  1287  smallest part 9.75e+05 s
    form plain  f 0      dt    1 yr  converged True  parts  80  fail  58  iters  2484  smallest part 1.44e+03 s
    form plain  f 0      dt   20 yr  FAILED  fail 149  iters  4206: ... down to 30.8 s, and the flow is supercritical in 2 cells (first: 13)
    form plain  f 1e-06  dt    1 yr  FAILED  fail  25  iters    30: ... down to 1.88 s, and the flow is supercritical in 46 cells (first: 13)
    form plain  f 1e-06  dt   20 yr  FAILED  fail  25  iters    13: ... down to 37.6 s, and the flow is supercritical in 46 cells (first: 13)

`return_diag.py` (Newton of the first part of the return, 20 yr; outputs
`return_diag_f<f>_<start>_full_output.txt`):
- f = 1e-6, own start: tributary 1 at its small discharge's depth (1.3e-4 to 1.8e-4 m)
  under the whole discharge, Froude up to 2.05e5, every node flagged supercritical;
  the first residual is the bed balance of its last node, 1.1e19 m (the transport law
  at that velocity); no damping lowers it. No part of any length can start.
- f = 1e-6, rescaled start: tributary 1 at 0.52 to 0.72 m, Froude at most 0.815, no
  node flagged; the solve stalls at 72.8 m in the bed balance of the trunk's node 1.
- f = 0, own start (critical depth where the water returns): tributary 1 at Froude 1;
  the residual is in the bed balances of the trunk (node 1) and of tributary 0 (nodes
  12, 13), 160 m falling to 43.2 m, then no damping lowers it.
- f = 0.5, own start: tributary 1 at 0.09 to 0.40 m under twice its discharge,
  Froude up to 11.5; first residual 4.78e3 m (bed of tributary 1's head), 509 m when
  the damping gives out.
- In every case at f <= 1e-6 tributary 0, whose discharge never changed, has cells
  flagged supercritical (nodes 13 to 17 and 19) and Froude up to 1.97: the deposit
  built at the junction while the trunk had half its water (next section).

Interpretation: from f = 1e-6 the return fails because the start is a film far above
critical flow, a state from which no part can begin; the rescaled start removes that.
What is left, at every f, is the bed's answer to a doubling of the trunk's discharge
over a deposit laid down at the junction: residuals of tens of meters in the bed
balances of a 20-yr step, which the halving of parts follows. AW reads it as a real
shock; the solve gets through it with steps of 1 yr.

### Found on the way: the fifth step after the cut fails at f = 1e-3 and 1e-12 (`step5_diag.py`)

The baseline table (section B) ran six steps after the cut, where the earlier notes
ran four. At f = 1e-3 (plain) and 1e-12 (both forms) the fifth step raises after
240 and 191 parts: "does not converge at any length of step down to 21.8 s (18.9 s),
and the flow is supercritical in 5 (3) cells (first: 0)". `step5_diag.py plain 1e-3`
(output `step5_diag_plain_f1e-3_output.txt`), the state before that step, tributary 0:
the lower nodes carry a deposit (thalweg 112.68 m at its last node against 99.97 m at
the trunk's first, 1 km below), the channel narrows from 102 m at the head to 9.4 m
at node 18 and is gone at node 19, and nodes 12 to 17 run just over bank (h 0.71 to
1.04 m against banks of 0.68 to 0.93 m) with in-bank Froude 0.67 to 0.78 and are
flagged supercritical by `_supercritical` (the specific energy of the divided section
falls as the depth rises just above the banks). The first part of that step, 37.6 s,
converges in one iteration from that state; the failure comes later in the step.

Interpretation (hypothesis, not followed further): this is not the small discharge of
tributary 1 but the trunk's loss of half its water, which leaves tributary 0's load
to build a deposit at the junction; the cells just over bank are the range in which
the divided section's specific energy falls with depth, which the stability floor
(`stability_floor`, off in `evolve` by default) was built for. It belongs to the
floor's work (another branch) and is not treated here. Reproduction:
`PYTHONPATH=<src>:. python step5_diag.py plain 1e-3`.

### 4. The overflow of `exp` in `_width_relaxation` (`overflow_diag.py`)

Under errstate(over="call"), the callback reads the locals of `_width_relaxation` at
each event (baseline source; outputs `overflow_diag_<form>_f<f>_output.txt`):

    form plain,  f = 0:     14 events (step 3 after the cut)
    form scaled, f = 1e-12: 30 events (step 3)
    form scaled, f = 1e-9:  15 events (step 1)
    every event: line `x = np.where(moving & (gap != 0) & (arg > 0), b_eq - gap * np.exp(-arg), x)`,
    part k >= 1 of the relaxation (none at k = 0), one cell, arg -1.9e3 to -1.82e4,
    |gap| / b_eq 3.0e-16 to 4.1e-16, |g| 2.6e-18 to 6.6e-18 m/s, sign of g against g0
    flipped in 59 of 59 cells, value kept by the np.where: never.

Interpretation: a cell has reached its balance b_eq to rounding in an earlier part of
the relaxation; the rate at that width is rounding (1e-18 m/s) and has the other sign,
and divided by a gap of one unit in the last place it gives arg of order -1e3 to -1e4.
exp(-arg) overflows for a value that `np.where` throws away. The limit of the
expression where gap -> 0 is x = b_eq (or x unchanged, a rounding from it), which the
code already gives. The cure needs no clamp: take exp of the kept cells' arg alone
(0 elsewhere), so that every kept value is the same expression evaluated on the same
numbers.

## B. Choice of the start after a change (`start_candidates.py`, outputs in `candidates/`)

Candidates, put in by a wrapper of `_take_state` on the baseline source: "scaled",
h (Q_new / Q_old)^(3/5) where the discharge changed; "flow", the flow alone
(`_flow_only`, 40 iterations) from the last depth, taken where it converged; "both",
scaled then the flow alone. First step after the cut (plain form; the baseline from
the solver's own start in section C):

    f       start    parts  fail  iters  converged
    0.5     scaled     20    14    584   True
    0.5     flow       20    14    586   True     (flow alone converged)
    0.5     both       20    14    578   True
    1e-3    scaled     20    20    650   True
    1e-3    flow       18    18    523   True
    1e-3    both       18    18    517   True
    1e-6    scaled     19    19    546   True
    1e-6    flow       30    31   1508   False    (flow alone did not converge in 40)
    1e-6    both       18    18    573   True
    1e-9    scaled     19    19    625   True
    1e-9    flow       31    33   1620   False    (flow alone did not converge in 40)
    1e-9    both       18    18    521   True
    0       scaled     18    18    634   True
    0       flow       18    18    569   True
    0       both       18    18    561   True

Returns with the candidates (`candidates/return_<start>_f<f>_dt<dt>_output.txt`):

    f 0.5    dt  1 yr  scaled: 14 parts   both: 14 parts   (baseline 13)
    f 0.5    dt 20 yr  scaled: 44 parts   both: 42 parts   (baseline 45)
    f 0      dt  1 yr  scaled: 83 parts   both: 88 parts   (baseline 80)
    f 1e-6   dt  1 yr  scaled: 80 parts   both: 88 parts   (baseline: fails)

First choice: the rescaled start alone. It removes the pond (30 and 31 parts, under-
converged, to 19, converged) and the supercritical film of a return (a failure to 80
parts); the flow alone before the step gained one or two parts on the first step after
a fall but cost five to eight on the 1-yr returns. Built (from `_take_reach` returning
the discharge before the read), with tests; the full suite then failed in one test:

    FAILED tests/test_discharge_each_step.py::test_the_evolving_channel_takes_a_doubled_discharge_as_a_solver_set_up_with_it
    AssertionError: assert 0.36964089151331336 < (1e-06 * 13.485602132348504)
    all: 648 passed, 1 failed

That test holds a property of the design: a solver that saw the discharge change and
one that takes up the same state from the network (`resume=True`) step alike, because
the state lives on the network. The rescaled start reads the discharge before the
change from the solver's memory, which the resumed solver does not have; the two
start from different depths, take the step in other parts, and their thalwegs differ
by 0.37 m of a 13.5 m change (the time-stepping error of another split). Not built
(reversed before any commit; its diff is kept as a record: `rescale_start.diff`).

### The start built: the flow alone, where the depth is not the flow (`gate_probe.py`)

A start that reads only the network: where the depth on the network does not satisfy
the flow's energy equations (`_energy_rows`) over the bed and widths as they stand at
the discharge as it stands, to the step's own tolerance, the depth is replaced by the
flow alone (`_flow_only`) solved from the normal depth (`_normal_depth`, the h_ref of
`_depth_scale` before its rounding), where that converges; else nothing is done
(`_start_flow`, called at the start of `_march`). It is the second candidate of the
brief with a start that needs no memory; "both" of the table above is the same up to
the start of the flow solve, which does not change the flow it converges to.

Check that it leaves ordinary runs alone (`gate_probe.py`, baseline source; output
`gate_probe_output.txt`): the largest |energy row| of the state on the network after
every converged step, both forms:

    gravel   (20 steps of 50 yr)  at construction 1.421e-14 m; after a step at most 5.893e-07 m
    sand     (20 steps of 5 yr)   at construction 3.553e-15 m; after a step at most 4.725e-08 m
    Y        (10 steps of 25 yr)  at construction 3.553e-15 m; after a step at most 7.584e-08 m
    trib f=1 (8 steps of 20 yr)   at construction 1.421e-14 m; after a step at most 7.022e-07 m
    just after a cut to f = 0.5, 1e-3, 1e-9, 0: 3.750, 5.000, 5.000, 3.750 m

Below the tolerance 1e-6 m after every converged step (as it must be: those rows are
the third block of the coupled system, which converged to it), meters after a cut.

The threshold is the step's own `tol`; no new number. Where a step was accepted
under-converged (the warning "Newton did not converge"), the next step starts from the
flow: a change of results only where the step before had already failed.

Built (`flow_start.diff`, tests `flow_start_tests.py`: six tests, each failing with
`_start_flow` made a no-op, `bite_start_output.txt`; the resume test passes). The full
suite then failed in three tests (`suite_flow_start_output.txt`):

    FAILED tests/test_dynamic_confluence.py::test_a_tributary_with_no_channel_at_the_junction_cuts_one_again[3-200]
        assert formed == 3 and erased == 0 ...   (erased 3)
    FAILED tests/test_flow_after_edit.py::test_a_solve_after_a_channel_is_cut_starts_from_a_flow_that_holds
        assert not solved._closed.any()
    FAILED tests/test_base_level_fields.py::test_the_evolving_channel_follows_base_level_as_a_solver_set_up_there_would
        RuntimeError: ... does not converge at any length of step down to 63.9 s, and the
        flow is supercritical in 11 cells (first: 0)
    all: 646 passed, 3 failed

At unchanged discharge the depth on the network is also not the flow where a channel
was formed in the last part of a step (the water surface is kept, `_march`) or where
base level moved; the start then fires and changes those runs: it is the flow solve
after an edit (`_flow_after_edit`, an option, off by default) at every step boundary.
In the base-level case the flow solved from the normal depth left a state from which
the step failed. Not built (reversed before any commit; record kept).

### STOPPED on the start: the design question for AW

No start found meets all three of (1) a solver that saw a change and one that takes up
the same state with `resume=True` step alike (`test_discharge_each_step.py`,
`test_base_level_fields.py`); (2) results unchanged to the bit where the discharge does
not change, channels formed and base levels moved included; (3) a better start after a
change of discharge. A start from the solver's memory of the discharge breaks (1); a
start read from the network alone (depth not a flow) breaks (2). Options:

- (a) The rescaled start h (Q / Q_last)^(3/5) from memory (built, measured: section
  B), with test (1) for the discharge relaxed: a solver that saw the change starts
  better than one that takes up the state. 0.37 m of 13.5 m in that test.
- (b) The discharge that the depth belongs to written on the network with the depth
  (a segment field, say `Q_of_h`, written by `_write_fields` and `solve_flow`), the
  start rescaled by Q / Q_of_h where they differ. State on the network, no memory;
  (2) holds (births and base level do not touch it); (1) holds where the state taken
  up includes that field: the resume tests copy z, thalweg, b, h and would copy it
  too. Not built: a new field of the state, AW's to decide.
- (c) The depth carried as eta = h / h_ref(Q) on the network in place of h (Stage 2 of
  the scaled depth, FRAME): the same as (b) in another form, larger.
- (d) The flow alone at the start where the depth is not a flow (built, measured
  above): keeps (1), breaks (2) after births and base-level moves.

Without one of them the stall stays: 30 to 33 parts, the last under-converged, at
f <= 1e-6; and a return from 1e-6 fails at once.

## C. The table: six steps after the cut (`parts_table.py`, outputs `before/`)

Baseline source; columns per step: parts / failed solves / Newton iterations summed /
every part converged / smallest depth in tributary 1 [m] / wall seconds (the machine
was shared by three agents, load 25 to 70: compare seconds within a row only).
Command: `bash run_table.sh <base src> before`.

    plain f=1:     1/0/2/True/0.589/0.1  1/0/2  1/0/2  1/0/2  1/0/2  1/0/1
    plain f=0.5:   20/14/538/True/0.0969/22.6  14/6/159  2/0/7  1/0/4  1/0/4  15/4/124
    plain f=1e-3:  18/18/712/True/0.00831/32.0  2/0/8  2/1/58  1/0/7  240/243/5714/False, stopped (a)
    plain f=1e-6:  30/31/1508/False/1.32e-4/35.8  2/0/8  2/1/58  1/0/10  1162/1147/21980/False, stopped (a)
    plain f=1e-9:  31/33/1620/False/2.09e-6/41.5  2/0/8  2/1/58  1/0/10  1721/1672/30799/True  15/14/916
    plain f=1e-12: 33/37/1776/False/3.31e-8/46.7  2/0/8  2/1/58  1/0/10  191/200/4740/False, stopped (a)
    plain f=0:     not recorded: the run was stopped by hand in its fifth step after
                   3 h 52 min (it prints only at the end); the first step at plain f = 0 is
                   in docs/analysis-scaled-depth (18 parts, converged)
    scaled f=1:    as plain
    scaled f=0.5:  20/14/542/True/0.0969/32.9  14/6/158  2/0/7  1/0/4  1/0/4  15/4/124
    scaled f=1e-3: 18/18/708/True/0.00831/28.4  2/0/8  2/1/58  1/0/7  291/243/7637/True  29/26/1388
    scaled f=1e-6: 30/31/1525/False/1.32e-4/56.6  2/0/8  2/1/56  1/0/10  443/407/10090/True  15/14/1009
    scaled f=1e-9: 31/33/1630/False/2.09e-6/55.2  2/0/8  2/1/58  1/0/10  268/257/7187/False, stopped (a)
    scaled f=1e-12: 33/37/1782/False/3.31e-8/59.9  2/0/8  2/1/58  1/0/10  191/200/4622/False, stopped (a)
    scaled f=0:    18/18/705/True/0/64.1  2/0/8  2/1/58  1/0/6  373/335/10004/True  9/7/485
    (a) "does not converge at any length of step down to 18.9 to 36.6 s, and the flow
        is supercritical in 1 to 5 cells": the fifth step, section A ("Found on the way")

Sediment budget over the six steps (or to the failure), relative to the change of
stored volume: 1.1e-8 (f = 1), 1.1e-6 (0.5), 4e-9 to 1.4e-7 (smaller f).

After: the solver's results are unchanged by this branch (the only change to the
solver is the overflow, below: equal to the bit), so the table after is this table;
no start was built (section B and the stop).

## D. The overflow, after (`overflow_check.py`, outputs `overflow_check_{write,compare}_output.txt`)

Baseline written under numpy's default errstate, the change compared under
errstate(all="raise", under="ignore"), both forms: gravel, sand, Y mobile-bed runs
(20, 20, 10 steps) and parts_table's network cut to 1e-9, 1e-12, 0 (two steps on,
three off): 12 of 12 runs with no floating-point event, every thalweg, floodplain,
width and depth equal to the bit (largest |difference| 0.0e+00). Before, the
six-step runs of section C counted 14 to 2697 overflow events where there were any
(plain f = 0 in `overflow_diag_plain_f0_output.txt`; the others in `before/`).

Test: `tests/test_small_discharge.py::test_the_width_relaxation_does_not_overflow_near_a_balance`
(a state captured on its 5-node network, scaled form, f = 1e-12: cell 3 at its
balance to 1.7e-16 of its width, arg -7.9e3 in the 15 parts after the first). On the
baseline export it fails: `FloatingPointError: overflow encountered in exp`.
Full suite with the change: `all: 644 passed, 0 failed` (643 + 1); the golden
subset is part of it.

Not touched, not met: the line before, `arg = (dt / m) g / gap`, runs under
errstate(divide, invalid ignore) but not over; a gap of a denormal could overflow it.
No event there in any run above.

## E. Proposals and open items (each AW's to decide)

- The start after a change of discharge: options (a) to (d) above. Recommendation:
  (b), the discharge of the depth on the network beside the depth; measured with the
  same start as (a): the stall at f <= 1e-6 goes (31 parts under-converged to 19
  converged) and a return from 1e-6 runs (fails at once to 80 parts in 1-yr steps).
- Proposal held from (d): the gate "an energy row off by more than the step's tol"
  (no new number).
- The return in one 20-yr step from f = 0 and 1e-6 still fails with the rescaled start
  (153 and 219 failed solves, one supercritical cell in tributary 1); with
  scaled-then-flow it went through from f = 0 in 770 parts (6640 s) and failed from
  1e-6 (353 failed solves). The bed's answer to the doubled trunk is a shock that the
  halving of parts follows slowly; with steps of 1 yr every start runs.
- The return in one 20-yr step with the stability floor on (`FLOOR=0.1 ... return_table.py`,
  `candidates/return_floor_own_f0_dt20_output.txt`), from f = 0 with the solver's own start:

      form plain  floor 0.1  f 0  dt 20 yr  start last  converged True  parts 165  fail 105  iters 4234

  (without the floor: fails after 149 failed solves). The same from 1e-6, and both with
  the rescaled start, were stopped by hand after 1 h 32 min without a result.
- The fifth step after the cut (section A): a deposit at the junction and cells just
  over bank in tributary 0; for the stability floor's work.
- The alternation (A.5): the fitted friction weight (`friction_fit`) removes it; the
  default weight is AW's.
- The candidate runs "flow" at 1e-6, 1e-9 and "both" at 1e-3 were stopped after their
  first four steps (only their first step is used above).


## The start, built (2026-12-05, main session, after AW's decision for option (b))

AW: "I agree to hold the additional prior state". Commit 78e355f on `feature/dynamic-width`: the
segment field `Q_of_h`, written with the depth; `_take_state` starts a step from
h (Q / Q_of_h)^(3/5) where the two differ. Rerun of `parts_table.py plain <f>` at that commit
(outputs in `after/`; the `before/` tables are at 6b1a714):

| f | step 1 before (parts / fail / iters / converged) | step 1 after |
|---|---|---|
| 1e-9 | 31 / 33 / 1620 / False | 19 / 19 / 625 / True |
| 1e-6 | 30 / 31 / 1508 / False | 19 / 19 / 546 / True |

Steps 2 to 4 are as before. Step 5 is NOT cured and is not the start's to cure: at 1e-6 it stops
with the same error as before (after 458 parts in 356 s, against 1162 parts in 5631 s); at 1e-9 it
now stops with that error after 315 parts in 370 s, where before it got through in 1721 parts and
7708 s. This is the step-5 finding above (tributary 0, a deposit at the junction, cells just over
bank). Open.


## The same table at a held width (2026-12-06, main session; AW is in the static-width phase)

`WIDTH=fixed python parts_table.py plain <f>` (outputs in `held/`): the width held at the width
law's balance at the start (the solver built again with `width="fixed"` on the same state), all
else as above. First step after the cut:

| f | parts / fail / iters / converged | |
|---|---|---|
| 0.5 | 7 / 7 / 237 / True | all six steps run |
| 0.48 | 5 / 4 / 186 / True | all six steps run |
| 0.46 | | did not finish its first step in 605 s (stopped by hand) |
| 1e-3 | 21 / 29 / 871 / False | stops: "does not converge at any length of step down to 37.6 s" |
| 1e-6 | 21 / 29 / 854 / False | the same |
| 0 | 21 / 29 / 865 / False | the same |

(f = 1 changes nothing and the script's relative budget divides by zero.)

Measurement: at a held width the run fails in the FIRST step for every cut below a value between
0.46 and 0.48, and runs all six steps above it. The fifth-step failure of the dynamic-width table
is not met, because no cut that deep gets that far.

Hypothesis, tested by one prediction: the trunk keeps the width of 200 m3/s and carries
(1 + f) / 2 of it; a channel set up at 1.2 of the critical Shields number, at a held width and
slope, with depth as Q^(3/5), is at the critical Shields number at 0.738 of its discharge, that is
at f = 0.476 (`held/threshold_arithmetic.txt`). The boundary found, between 0.46 and 0.48, holds
that value. So the failure is the bed of a held channel falling below its threshold of motion: the
stall already known for a held gravel channel wider than its threshold width. Not yet looked at:
what the solve does there (which rows do not close), and a cut that stops only the tributary's
bed and not the trunk's.
