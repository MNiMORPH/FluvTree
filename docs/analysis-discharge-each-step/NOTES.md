STATUS: COMPLETE

# Discharge and sediment supply read from the network at every step: build notes

Specification: `docs/PROPOSAL-discharge-each-step.md` (approved by AW), with
clarifications relayed from AW during the build: (1) in the diffusion solver (the
GRLP form) a supply and a head slope stay equivalent through the power law, a held
supply converted to the head slope at each step with that step's discharge; the
equivalence is given up only with backwater hydraulics (the finite-volume solver
with `hydraulics`, the evolving channel), where a supply enters as a flux. (2) At
exactly Q = 0 every quantity takes its limit as Q -> 0+ (no velocity, friction
slope, transport or exchange; depth zero, water surface at the bed), written in
directly or posed so the ratio is never formed; no floor on depth or discharge.
(3) Measure (not build) the conditioning of the evolving channel's solve at
small discharge, for AW's question about solving for a scaled depth.

## Decisions not settled by the proposal (each a PROPOSAL for AW)

- `set_Q_s_0(value, head=None)`: `head` is the head SEGMENT id (as `from_arrays`
  orders S0 by head segment); `network.head_node(seg)` gives the node. Writing a
  supply REMOVES the head's `S0`, so that the head says which it carries.
- The network-wide `Q_s_0` (graph attribute, what `from_arrays(Q_s_0=...)` writes,
  as before) stands for every head that has no node field `Q_s_0` of its own.
  It and a head's `S0` together are the overconstrained case.
- `from_arrays`: `S0`, `x_bl`, `z_bl` now default to None; it raises TypeError
  where z_bl is missing or neither S0 nor Q_s_0 is given (misuse errors).
- No `set_S0` setter was added (not asked for).
- The continuity check has its own class, `DischargeContinuityWarning`; it and
  `OverconstrainedHeadWarning` live in `fluvtree.solvers.base`. Both are issued
  where the discharge or a head's boundary is read and found changed (at
  construction, and before a step after a change), not every step: once per run
  for a run whose discharge does not change, once per change otherwise. No flag is
  stored.
- The old warning about a dry branch joining a wet one is kept, issued at the same
  moments.
- A valley width `B` change rebuilds the default rectangular storage geometry; a
  geometry given to the constructor is kept as given.
- After a change of discharge the BDF2 history of the finite-volume and diffusion
  solvers is kept (nothing set up anew); the evolving channel drops what it
  remembered of its last step (`_part`, `_fill_rate`, `_net_accepted`), as it does
  when another process changes its state, so that it matches a solver that takes
  up the state with `resume=True`.

- Where water returns to a node of the evolving channel whose depth is zero,
  the flow's iteration starts there from the critical depth of its channel
  (`_take_state`): a starting value, replaced by the energy equation; without it
  Newton cannot leave depth zero (the friction slope of a discharge at depth
  zero is unbounded).
- The evolving channel's initial channel (no `resume`) still needs discharge at
  every node: the width law's balance at no discharge has no meaning. A
  `ValueError` says to set up with discharge and take it away afterwards, or to
  use `resume=True`.
- Where no water at all arrives at a node from above (every node above it dry),
  each node above has a share of zero (`_w_up`, `_q_share`).
- A held supply at a head with no discharge still enters (as its definition
  says); in the diffusion solver its conversion to a head slope then divides by
  the discharge (an infinite slope). Not changed; a head that should stop
  supplying with its water should hold a slope.
- The other processes that read `S0` at every head (`TransportLimitedRate`,
  `fluvtree.analysis.network`, the `GRLP` adapter) were not changed: a head with
  a supply alone is not readable by them.

## What was built (commits)

- b633fff network: `set_Q_s_0`, `head_node`, `from_arrays` takes a supply or a slope.
- 144acbd solvers read `Q`, `B` and the heads before every step
  (`LongProfileSolver._read_reach`, `_check_reach`; `_take_reach` per solver);
  the two warnings; test builders give one head boundary; new tests.
- c1766d8 `set_supply_from_slope` (processes) and `supply_from_slope` (solvers).
- b131db6 no flow, no change at the limit Q -> 0+ (evolving channel, diffusion stencil).
- 209e616 the limits cost nothing where every node has discharge.

## Where the zero-discharge limits are written in (evolving channel)

Every mask is `Q == 0` of that evaluation (`_section` from its argument `Q`;
elsewhere `self._Qn`, read with the discharge); where Q > 0 every value is the
expression it was (checked to the bit, below).
- `_section`: friction slope, velocity, the bed-stress slopes (Debord), the
  unit transport law and the narrowing term, the velocity head, the exchange
  `X` and its rate `relax`, and `top`, `lift` of the Rouse layer: zero, written
  in (`_flowing`); `phi` and the velocity over a safe denominator (the limit 0).
- `_floor_raw`: the same for its velocity head and friction slope;
  `_floor_table`: a node with no discharge has n = 1 at every depth, so its grid
  is taken on 1 m (no range found).
- `_section_with_partials`, `_energy_rows`: the difference step in depth at a
  node with none is 1e-7 m (its section is E = h at any depth).
- `_fitted_weight`: S / h set to 0 at a node with none (it enters only that
  node's own energy row, replaced).
- `_faces` ("law"): below a node with none, the derivatives of the law in R and S
  are zero (the slope carried there is zero), and its depth is not divided by.
- `_system`, `_energy_rows`: the energy row of a node with none is h = 0 (the
  limit: depth zero, water surface at the bed), its Jacobian row the identity.
- `_newton`, `_flow_only`: a node with none may stand at depth zero.
- Diffusion `_assemble`: at a node with Q = 0, `C1 dQ / Q` is its limit
  `C0 S**(p-1) dQ / B`.

## Quotients with no finite limit as Q -> 0 (for AW)

- The friction slope `(Q / K(h))**2`: along normal flow it stays the bed slope
  as Q -> 0 (depth as Q^(3/5)), along a pond it is 0. Its limit depends on the
  path; it is written as 0 at Q = 0. It enters nothing but the dry node's own
  energy row (replaced by h = 0) and the transport law, which is zero at R -> 0
  either way.
- `S / h` in the fitted friction weight's r: grows as Q^(-3/5) in normal flow;
  psi(r) -> 1 has a limit. Written as 0 at Q = 0 (enters only replaced rows).
- `Hp / h` in the Rouse layer: unbounded; `top`, `lift` -> 0 have limits.
- Face rule "law": a ratio of a wet cell's R or S to a dry cell's above it in
  the same segment (discharge rising from zero along a segment) is bounded only
  by `_face_log_floor` (1e-12): ((x + e) / e)**(1/4), up to about 1e3. Not met
  where a whole branch is dry (the cell above a junction is the cell itself).
- Velocity Q / A -> 0 as Q^(2/5), measured: max u in the tributary 0.1170,
  7.370e-3, 4.651e-4 m/s at f = 1e-3, 1e-6, 1e-9 (ratio 15.9 per factor 1000,
  1000^0.4 = 15.85); depth 8.311e-3, 1.316e-4, 2.085e-6 m (ratio 63.2,
  1000^0.6 = 63.1). Exchange `Qc / h` -> 0.
- A held SUPPLY at a dry head: the diffusion solver's conversion divides by Q.

## Checks (command and pasted output)

Baseline, full suite on a clean export of ff9aff5 (`git archive ff9aff5`, run in
the scratchpad so that edits in the worktree could not reach it):

    all: 579 passed, 0 failed, 0 skipped or expected to fail, in 227 s (51 files, 98 jobs, 8 workers)
    real	3m54.270s

After the solvers read Q, B and the heads before every step, and the test
builders give one head boundary (full suite, with a `sitecustomize` hook on
`PYTHONPATH` that logs every `OverconstrainedHeadWarning` and
`DischargeContinuityWarning` to a file; the hook was checked to log on a network
given both):

    all: 579 passed, 0 failed, 0 skipped or expected to fail, in 185 s (51 files, 98 jobs, 8 workers)
    real	3m11.315s
    (log file not created: neither warning was issued anywhere in the suite)

The network change alone (b633fff) on a clean export: 579 passed, 0 failed.
At 144acbd: 587 passed. At c1766d8: 588 passed. At b131db6: 595 passed. At
209e616 (`tests/run_tests.py all`):

    all: 595 passed, 0 failed, 0 skipped or expected to fail, in 114 s (52 files, 99 jobs, 8 workers)
    real	1m57.623s

Golden references (`tests/run_tests.py golden`, at 209e616): 50 passed, 0 failed
(GRLP, SRLP, HEC-RAS, MASCARET, D-Flow FM, SOBEK-RE). Results unchanged to the
bit where discharge does not change (`unchanged_check.py`, the same five runs
with the sources of ff9aff5 and of 209e616): `unchanged_check_output.txt`, every
run "identical to the bit: True", each run having moved its bed (0.22 to 82.8 m).

Each new test fails without its change (`bite_reach_output.txt`; plugins in this
directory, `pytest -p <plugin>`): `without_rereading` (Q, B, heads read once):
7 of 8 fail; `without_warnings`: the two warning tests fail;
`without_supply_from_slope`: that test fails; `without_zero_limit` (the touched
methods of the evolving channel and the diffusion solver from c1766d8): the six
zero-discharge tests of those two solvers fail or error. The finite-volume case
of the very-small-discharge test passes without it: that solver took Q = 0
before this work (its dry faces), and the test records its behavior.

Timing (`timing_check.py`, one step per call of evolve, best of three, with the
sources before and after; `timing_check_output.txt`): finite volume 0.196 /
0.194 s, diffusion 0.986 / 1.000 s, evolving channel 0.983 / 1.007 s; an earlier
pair 0.984 / 0.987 s. The reading costs nothing measurable. (Before 209e616 the
masks cost the evolving channel 17 %, 0.98 against 1.16 s; profiled to
`_section`, called about 25,000 times by the width relaxation.)

Discharge doubled between steps: `test_a_doubled_discharge_reaches_the_faces_and_the_bed`
(finite volume, diffusion: the faces carry the new discharge, the lower half
with twice the water cuts down by more than 0.1 m);
`test_the_evolving_channel_takes_a_doubled_discharge_as_a_solver_set_up_with_it`
(against a solver taking up the state with `resume=True`: thalweg and width
equal to 1e-6 of the change). Supply against slope:
`test_held_supply_against_held_slope_when_the_discharge_doubles` (supply held
exactly; slope passes more than 1.5 times; beds differ by more than 0.1 m;
diffusion head slope equals `_S0_from_Qs0` at the new discharge).
`test_set_supply_from_slope_is_the_transport_law_at_the_head`: equal to
k_Qs Q S^(7/6) to 1e-12 (GRLP form), and to b q(R, S) of the closure's unit law
at the self-formed width to 1e-9 (confined), and the evolving channel's to the
closure's sediment discharge to 1e-9.

Tributary switched off (tests, gravel, tributary 20 of a trunk 120 m3/s): its
thalweg, floodplain and width are equal to the bit through three steps of 20 yr
with none; depth 0, water surface at the bed; friction slope, loads, exchange,
rate of width all 0; the trunk runs on. From one state, a step at no discharge
and one at 1e-9 of its own give beds equal to 1e-6 m (the step's tolerance;
measured 8.0e-8 m against a change of 0.028 m in the step). Sediment: stored
volume against (supply - outflow) dt over one part, to 1e-9 of the stored.
Water returning: the tributary flows (depth above 0.1 m) and its bed moves.

Small discharge, evolving channel (`zero_discharge_check.py`, tributary 1 of
100 m3/s at f times its discharge, trunk the sum; steps of 20 yr; outputs
`zero_discharge_check_f*_output.txt`). Off steps: Newton iterations (last part),
parts, cond(J of `_system`), smallest depth:

    f = 1     2  1  6.3e2   0.589 m     (nothing switched)
    f = 1e-3  4 18  4.1e6   8.31e-3 m   later steps 2, 2, 1 parts; cond 4.9e6, 6.4e6
    f = 1e-6  4 30  2.6e8   1.32e-4 m   later 2, 2, 1; cond 3.1e8, 4.1e8
    f = 1e-9  4 31  1.7e10  2.09e-6 m   later 2, 2, 1; cond 2.0e10, 2.6e10
    f = 0     4 18  3.6e5   0           later 2, 2, 1; cond 3.1e5, 3.6e5

  (the fourth off step reaches cond 1e12 to 2e14 at every f including 0: a
  state of the trunk, not of the dry node). The condition number grows as
  1 / h, about Q^(-3/5) (x 64 per factor 1000 of Q); the limit row at Q = 0 has
  none of that growth. Thalweg change of tributary 1 while off at f > 0:
  8.04e-2, 8.04e-5, 8.04e-8 m per step at f = 1e-3, 1e-6, 1e-9, linear in f,
  floodplain and width unchanged. HYPOTHESIS (not checked): the head's slope
  passes a supply proportional to Q (a self-formed gravel channel at the head),
  which settles in the head cell, where the old wide channel at a film of depth
  carries nothing.

Water returning in one 20-yr step to that tributary (trunk doubling from 100 to
200 m3/s): fails at every f, 0 included ("does not converge at any length of
step down to 20.6 s / 37.6 s"). The same network takes it with steps of 1 yr
(80 parts, 104 s), and takes the tributary back from HALF its discharge in 45
parts (68 s; `return_probe.py`): a large step in the discharge at a junction is
hard for the solve with or without zero discharge. In the tests' network
(tributary 20 of 120) it returns in one step.

Finite volume and diffusion (`fv_zero_discharge_check.py`, sand, tributary
off): the bed of the dry tributary keeps moving by 1/3 of its last change each
step (0.164, 0.0547, 0.0182, 0.0061 m; ratio 0.333333): the BDF2 history, with
no flux. f = 1e-9 against f = 0: 6.5e-8 m (finite volume), 1.0e-7 m
(diffusion); f = 1e-6: 6.5e-5, 1.0e-4 m (linear in f).

## Dead ends

- A first baseline run was started in the worktree itself while editing; it
  would have imported the edited sources part-way and was stopped. The baseline
  above is from a clean export.
- A comparison of f = 1e-9 against f = 0 over whole runs switched off from full
  discharge differed by 3.3 mm: the first step off is taken in other parts at
  1e-9 (25 parts, the depth falling five orders) than at 0 (9 parts), and the
  two differ by the time-step error. The test therefore steps both from one
  state.
- The first nan in the Jacobian at Q = 0 came from the face law's derivative
  in S at a slope of zero (0 / 0), now zero below a node with none.
