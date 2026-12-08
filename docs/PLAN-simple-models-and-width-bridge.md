# Plan: simple fixed-width models with benchmarks, and a bridge for the width

Written 2026-12-03 at AW's request. Status: PROPOSED, nothing below is started
except where "exists" is written. Tip when written: 625fb75 on
`feature/dynamic-width`.

AW's two directions:

1. Build simplified versions inside FluvTree (fixed channel width without a
   floodplain; fixed width with a floodplain), produce simple results, and
   benchmark them against existing one-dimensional models (HEC-RAS, Delft3D, or
   others), with unit tests and golden tests. Then return to the
   morphodynamics. The GRLP and SRLP comparisons should have unit or golden
   tests too.
2. Time steps longer than the response time of the width mean that the width
   should have reached its equilibrium. Find an analytical or semi-analytical
   solution for the width as it approaches equilibrium and use it to bridge
   those steps. Open: how it couples upstream and downstream, and whether an
   iteration with near neighbors could be fast and parallel.

## What exists (checked 2026-12-03)

| Tier | Model | State | Checked against |
|---|---|---|---|
| 0 | Normal flow, width from the closure (GRLP, SRLP) | exists | GRLP: golden file `tests/gravel_river/reference.npz` (3 tests) and a live run to machine precision (1 test). SRLP: a live run only (1 test, skipped where the SRLP checkout is absent); no golden file |
| 1 | Fixed width, no floodplain, backwater (`FiniteVolumeSolver` with `GraduallyVariedFlow`) | exists | 17 tests: normal depth, an independent integration of gradually varied flow, conservation. No outside model |
| 2 | Fixed width beside a flat floodplain, backwater (divided channel) | exists for the flow | 7 tests against a hand calculation; MASCARET cases in `docs/analysis-mascaret-check/` (in the tests only through `test_debord.py`) |
| 3 | Fixed width with a floodplain that stores sediment (`EvolvingChannelSolver` with the width held) | NOT available: `k_w = 0` raises | nothing |
| 4 | Dynamic width | exists, in trial | tiers 0 at steady state (4 tests) |

On this machine: MASCARET (conda env `mascaret`), the Delft3D source tree
(`~/models/Delft3D`, not known to be built), BASEMENT 4.2
(`~/models/BASEMENT_v4.2.0_linux64_ubuntu24`, conda env `basement`), GRLP, SRLP.
HEC-RAS is not installed.

The probe of 2026-12-03 (`analysis-energy-forms/width_or_depth.py`) bears on
both directions: with the width all but frozen, the dynamic solver's Jacobian
is well conditioned under every face rule (53 to 2,560 for the two-cell mean);
with banks that respond in 0.07 yr it is singular for steps of 0.1 to 1 yr and
well conditioned again at 5 yr and 100 yr. The trouble is a band of step
lengths near the response time, not every step longer than it.

## Priorities

**A. Simple models and their benchmarks (first, the larger part).**

A1. Tier 3: let `EvolvingChannelSolver` hold its width (a named option, not
    coefficients of zero). Small change; my work. It also gives the dynamic
    solver its simplest configuration, the one the probe shows to be well
    conditioned.

A2. Golden tests for what exists, in the pattern of `tests/gravel_river`
    (a generator script, a stored reference with its provenance, a test that
    needs no outside model):
    - SRLP steady and transient profiles (today a live comparison only);
    - GRLP transient (today the golden file holds steady states);
    - the MASCARET flow cases, moved from `docs/` into the tests;
    - tiers 1 to 3 against each other where they must agree (tier 3 with no
      overbank flow against tier 1; tier 2 flow against tier 3 flow).
    Each test names the quantity the mechanism sets and reads that quantity.

A3. Outside benchmarks, flow first, then bed change:
    - flow: M1 and M2 profiles, a compound section, a confluence, in HEC-RAS
      (steady) and one Deltares model, beside the MASCARET cases;
    - bed change at fixed width under a backwater: aggradation behind a raised
      base level and a step in supply, against a mobile-bed model. This is the
      part with no outside check at all today.
    Stored as golden files with the outside model's input files and version.

A4. A short note of simple results (tiers 1 to 3 on the sand backwater), the
    first target.

**B. The bridge for the width (second, small and in parallel).**

B1. A one-day experiment, my work: replace the backward-Euler root for the
    width by the exact solution of a linear relaxation over the step,
    `b = b_eq + (b_old - b_eq) exp(-dt / tau)`, with `b_eq` and `tau` from the
    cell's state at the new time, and read the condition numbers of the same
    probe. One function, no switch, both limits (short step: the rate law;
    long step: the equilibrium width). It answers whether the band is a
    property of backward Euler or of the coupling.

B2. Coupling, to be decided after B1. The width law of a cell involves that
    cell alone, so widths need no neighbors and can be solved in parallel; the
    coupling runs through the water depth (from downstream, by the energy
    equation) and the sediment (from upstream). An iteration of sweeps is
    possible but is a Picard iteration, and the frozen branch's handoff
    records Picard diverging at a tributary junction. I would keep the width
    inside Newton unless B1 or the literature says otherwise.

B3. Literature (agent): how others treat a fast bank or width variable.

## Agents

All Opus; none needs to be Fable. The solver changes (A1, B1) and the review
of every test stay in the main session.

| Agent | Task | Returns |
|---|---|---|
| 1 | HEC-RAS on Linux: is there a steady and a mobile-bed engine that runs here without Windows; install it; run the M1, M2 and compound cases | a feasibility report, input files, profiles |
| 2 | Deltares: can the Delft3D tree here be built with one-dimensional flow and morphology (D-Flow FM 1D); if not, what is the least-cost alternative (SOBEK, BASEMENT 1D, MASCARET with COURLIS) | a feasibility report and a recommendation; no build beyond a trial |
| 3 | Literature on fast width or bank variables in long-profile models: quasi-steady closures, exponential integrators, singular perturbation, multirate methods; AW's papers in `~/Dropbox/references` first | an annotated list with what each method would need here |
| 4 | Golden-test builder for A2, in its own worktree, after A1 | generator scripts, reference files, tests; each test shown to fail when the mechanism is broken |

Agents 1 to 3 can start at once and in parallel. Agent 4 starts after A1.

## Held, not dropped

The law face (weighting 0, bounded widths), the switch of defaults, Wilcock and
Crowe in the dynamic gravel tests, and the Meyer-Peter and Müller closing
front, all as recorded at the end of `CHECKLIST-gravel-river.md`.

## Progress

**2026-12-03.**

- A1 done (6b3f690, a17c7dc): `EvolvingChannelSolver(..., width="fixed")` with
  the width in the segment field `b_engineered`, held; no channel erased or
  formed. `tests/test_fixed_width_dynamic.py` (8 tests): steady slope equals the
  closure's fixed-width law and the finite-volume solver's; the no-erase test
  fails without its guard. AW: later, the width may be changed by a decision
  imposed on the model during a run; not built.
- Sand backwater at fixed width (`analysis-fixed-width/`): under the standard
  step, 500 yr in 100 whole steps of 5 yr in 1 s, with the two-cell mean face
  and with three cells alike. Under the default (centered energy slope, face
  sections) it stalls at 10 yr, as the dynamic width does: that stall is the
  default's and not the width's.
- B1 done, and its premise corrected: the exponential approach to the balance
  has been the default width solve since 2026-11-29 (`_width_relaxed`,
  `_width_relaxation`); backward Euler is the option. The ill-conditioned band
  of the two-cell mean face is there under both
  (`analysis-energy-forms/width_solve_forms.py`): the exact solution does not
  remove it; three cells do. The literature agent's proposed cause (a fold of
  the backward-Euler root) is therefore not the cause.
- Agent 1 (HEC-RAS) done: `analysis-hecras-benchmark/REPORT.md`. Steady engine
  6.6 runs on Linux from a scripted run file; flow agrees with FluvTree's
  divided channel to 0.26 mm overbank at 500 m. No sediment on Linux without a
  template from one Windows run.
- Agent 3 (literature) done: `analysis-width-bridge-literature/REPORT.md`.
- Agent 2 (Delft3D) done: `analysis-delft-benchmark/REPORT.md`. D-Flow FM 1D
  is built with gfortran and runs flow and morphology.

**2026-12-03, later.**

- A2 done: `tests/golden/` and three test files (20 tests: SRLP, GRLP
  transients, flow against HEC-RAS, MASCARET and D-Flow FM), record and
  adopted tolerances in `analysis-golden-tests/REPORT.md`. No cross-tier
  transient test yet (a 2 to 3 mm residual is not understood).
- A3, bed change, done at fixed width without a floodplain against D-Flow FM
  1D (`analysis-bedchange-benchmark/`, agent's record; the comparison script
  reruns to its stored output). D-Flow FM at MorFac 100 and 200-m nodes against
  FluvTree on 500-m cells, to 50 yr: raised base level, largest difference in
  bed elevation 0.0073 to 0.1397 m where the bed rose 0.29 to 2.78 m; step in
  supply, 0.0354 to 0.0838 m where it rose 1.36 to 8.02 m. FluvTree's own
  500-m against 2-km cells differ by as much (0.011 to 0.153 m). Not yet a
  golden test.
- The overbank difference from D-Flow FM (1.2 cm) is explained
  (`analysis-delft-overbank/`, agent's record; its two comparison scripts rerun
  to their stored outputs): 0.0091 m because D-Flow FM's 1D equation has no
  velocity-distribution coefficient, 0.0027 m from its upwind depth at
  velocity points at 100-m nodes, 0.0002 m from the ramp at the bank step.
- Defaults of the dynamic solver switched (be9eb8a): standard step, transport
  law at the face from three cells. Three tests re-recorded. A fixed-width
  start with flow over low banks now starts at normal depth in the whole
  section (29b9542).
- Next: Wilcock and Crowe in the dynamic gravel tests; A4.

**2026-12-03, evening.**

- Supercritical flow is detected (5e980c9): a warning once per `evolve` call, an error where no part
  converges. Record: `analysis-fixed-width/supercritical_flow_output.txt`.
- Readings of D-Flow FM (flow, morphology) and HEC-RAS: `analysis-outside-solvers/`. Their devices tried on
  the gravel fill case: `analysis-outside-lessons/README.md`. None adopted; the failed solves there come from
  near-critical flow over cells whose channel was erased. 348 tests pass.
- SOBEK-RE's solver in D-Flow FM (`FlowSolver = implicit1d`) tried as a benchmark by an agent:
  `analysis-sobek-implicit1d/REPORT.md`.
- Next: AW's decision on near-critical flow over a floor without a channel; Wilcock and Crowe in the
  dynamic gravel tests; A4.
- Golden tests from the SOBEK-RE runs (`tests/test_golden_sobekre.py`, 6 tests): flow, and bed change at
  fixed width to 50 yr on the reference's own nodes (0.0009 to 0.0352 m where the bed rose 0.30 to 7.96 m).
  This is the bed-change golden test that A3 lacked.


**2026-12-03, late night.**

- Transcritical flow on a fixed bed, at AW's request: `analysis-partial-inertia/README.md` (last section) and
  `NOTE-velocity-head-fade.md`. The fading of the velocity head (trial option, off) makes every fixed-bed flow
  solve converge (54 of 54 against 11 of 18); the errors on 1,000-m cells belong to the averaging of the
  friction slope and go with the upper node's slope alone.
- Next: a friction weight set by cell length over backwater length (proposed); MASCARET's transcritical
  kernel on the same beds; then gravel and sand beds.

## Plan T: flow on cells that do not resolve the backwater (proposed 2026-12-03, late night)

AW: no remeshing if normal flow is a good approximation on unresolved cells and
the transition can be parametrized well; a fixed uneven mesh is not a solution,
because the morphology evolves. Measured basis:
`analysis-partial-inertia/fitted_weight_output.txt`.

- T1. The fitted friction weight inside Newton: psi(r) as a smooth function of
  the state, with its derivatives in the Jacobian; no lag, no switch. Check: the
  lagged trial's numbers on the three fixed beds, and iteration counts.
- T2. The break from mild to steep: a critical control. The faded equation puts
  the steep reach's normal depth at the break node where the depth is critical
  (0.1514 off at every spacing). Proposed form: the energy that the reach above
  sees at a node is not less than the least specific energy of that discharge,
  by a smooth maximum. Check: the break node, and the drawdown above it.
- T3. The jump: nothing more unless T4 says so (the ramp is 30 to 40 m long).
- T4. MASCARET's transcritical kernel on the three beds, and FluvTree against it
  at 10, 100 and 1,000 m.
- T5. The step of dE/dh at Fr = F_T: examine; smooth it only if Newton notices.
- T6. Mobile beds, gravel then sand: gap to the base model (a weight of 0.55
  cost 0.12 m against 0.026 m, not understood), the SOBEK-RE golden tests, the
  fill case.
- T7. Defaults, with tests shown to fail without each piece.

**Plan T, progress (2026-12-03, late night).** Record: `analysis-partial-inertia/README.md`.

- T1 done: `_friction_fit` inside Newton (7540b57), and the face follows the weight (0e03df8).
- T2 tried, not adopted (d653f62). T3: nothing built (the ramp is 30 to 40 m).
- T4: an agent's runs, `analysis-mascaret-transcritical/`.
- T5: on the fixed beds Newton takes 3 to 7 iterations with the fading; the step of dE/dh was not seen.
- T6 done for fixed-width gravel, the sand backwater and the gap to the base model; the gravel fill case is
  NOT better and its head is less accurate under the fitted weight. Open.
- T7: tests exist (9, c0bfbf2); the defaults are NOT switched, for the fill case.

**Fixed channel (2026-12-03, end of night).** AW: finish a fully working model for a stable bed and banks
first; a comprehensive suite across Froude number and geometry. Built: `tests/mixed_regime_cases.py`,
`tests/test_fixed_channel_flow.py` (111 tests), `analysis-fixed-channel/` (scorecard, README). Open for it: a
public flow-only method, a confluence, differing roughness, the fading's two numbers, defaults.
