# Build plan: base models and dynamic models

**Final plan, 2026-11-27, at AW's request** ("could you create a final plan to build this code?"; earlier the same
day: "Don't start building just yet. Just create plans and be organized."). **Nothing in it is built; building
starts on AW's word.** The physics is in `DESIGN-evolving-channel.md` (Sects. 5 to 7); this note is the organization
of the code, the order of work, the tests, and the points at which AW decides. `FRAME.md` holds the decisions.

## 1. The two categories (AW, 2026-11-27)

| | Base models | Dynamic models |
|---|---|---|
| What | GRLP and SRLP style | everything with a backwater, or with a channel and a floodplain |
| Flow | normal | gradually varied (normal flow where nothing ponds the river) |
| Channel width | the closure's equilibrium relation, capped by the valley | a state, changed by widening and narrowing |
| Coefficients | none | $\Xi$, $k_w$, and $k_n$ (default $8\,\Xi$) |
| Role | the models as published; **benchmarks** for the dynamic models | the new work |
| Code | `DiffusionSolver`; `FiniteVolumeSolver` without `hydraulics` | `EvolvingChannelSolver` |

**The rule:** no dynamic model calls the closure's equilibrium relation (`channel_width`, `channel_depth`,
`friction_slope_self_formed`) during a run. It may call it once, to set an initial condition.

**The tie:** a dynamic model in steady normal flow must arrive at the base model's profile, and at its width to
within an offset that is computed, not fitted (Sect. 6, risk 1).

## 2. Where the code breaks the rule today

Calls of the equilibrium relation outside the closures (`grep`, 2026-11-27, at 76a4abe):

| Where | What it does | Category | Under the rule |
|---|---|---|---|
| `solvers/finite_volume.py:189, 192` | width at the bed slope, normal flow | base | stays |
| `hydraulics.py:241` | normal depth at the outlet | boundary condition | stays (to confirm at stage 1) |
| `hydraulics.py:129, 156–157` | plain backwater: width at the local depth | dynamic | **breaks it** |
| `hydraulics.py:416` | floodplain backwater: width set at the start, then held | dynamic | initial condition; allowed |
| `solvers/evolving_channel.py:134` | initial width | dynamic | initial condition; allowed |
| `solvers/evolving_channel.py:183, 187` | width at the friction slope, every evaluation | dynamic | **breaks it** |
| `finite_volume.py:600`, `processes/alluvial.py:160` | a probe of whether the closure has a width | either | stays |

## 3. Proposal: one dynamic solver

GRLP or SRLP with a backwater equation (level B of `OVERVIEW-back-to-basics.md`; called the "one-elevation
backwater" in conversation, a name AW found confusing and that is dropped) has no width rule of its own once the
equilibrium relation is taken from it. **Proposed:** it is not rebuilt. The dynamic category is one solver, the
channel-and-floodplain solver, and "one elevation with a backwater" is its limit of fast exchange. The existing
GRLP-with-backwater code stays, marked in its docstring and in the README as using the equilibrium width under a
backwater, a known error, until the dynamic solver replaces it. The ways of running the model are then:

| | Normal flow | Backwater |
|---|---|---|
| **Base** (equilibrium width, one elevation) | GRLP, SRLP | not offered |
| **Dynamic** (width a state; channel and floodplain) | yes | yes |

This is AW's to accept or change (decision D1). The build proceeds on it as proposed: until the dynamic solver has
replaced the old path, the only act it asks for is a note in a docstring and the README, which a different answer
would undo in one commit.

## 4. How the code is organized

- **Branch.** A new local branch, `feature/dynamic-width`, on top of `feature/evolving-channel`, in the worktree
  `~/models/FluvTree-backwater`. Nothing is pushed or merged without AW's word.
- **Base models:** `solvers/diffusion.py` and `solvers/finite_volume.py` (without `hydraulics`). Not edited by this
  work, except for the note of D1. Their tests are the benchmarks and must stay green and unchanged.
- **Dynamic model:** `solvers/evolving_channel.py`, class `EvolvingChannelSolver`. Signature after stage 1:
  `EvolvingChannelSolver(network, closure, Xi, k_w, k_n=None, water_level="normal", ...)`. `Xi` and `k_w` are
  required and have no default; `k_n=None` means $8\,\Xi$.
- **What the dynamic model may ask of a closure:** the unit sediment discharge at a hydraulic radius and a slope
  (`_unit_sediment_discharge`), the resistance coefficient, the bank's critical stress, and `epsilon`. The first
  two exist. The critical bank stress exists as numbers in each closure (`tau_crit_bank` for sand;
  `tau_star_c`, `R`, `D` for gravel) and gets one method with one name in the base class, so that the width law is
  written once for both. It may not ask for `channel_width`, `channel_depth` or `friction_slope_self_formed` after
  initialization; the guard test holds it to that.
- **State per cell:** thalweg $z_t$, floodplain $z_f$, flow depth $h$, channel width $b$: four unknowns, one Newton
  system, backward Euler.
- **Tests:** `tests/test_dynamic_guard.py` (stage 0); `tests/test_evolving_channel.py` (stages 1, 3, 4, 5);
  `tests/test_dynamic_against_base.py` (stage 2). Test rivers: the gravel and sand rivers already in
  `test_evolving_channel.py`.
- **Diagnostics and benchmark scripts:** `docs/analysis-<topic>/`, each with its script, its output as written by
  the script, and a short README. Numbers quoted anywhere come from those output files.
- **Documents kept in step with the code:** `FRAME.md` at the end of every stage; `DESIGN-evolving-channel.md`
  where the build changes the design; the README and changelog when a stage changes what a user can run.

## 5. Stages

Each stage ends with its tests passing, each test shown to fail without the code it tests, a commit per logical
change, and a short report. No stage starts before the one above it is closed.

**Stage 0. The guard.** *Closed 2026-11-27 (8823757, fb4c5df; strict at 86563be).*
- Build: a test that runs each dynamic solver for a few steps with the closure's `channel_width`, `channel_depth`
  and `friction_slope_self_formed` replaced, after initialization, by functions that raise.
- It asserts on: the calls themselves (the quantity the rule is about).
- Expected: fails today (Sect. 2); marked as an expected failure until stage 1 closes, then made strict.
- Also: the docstring and README note on GRLP with a backwater (if D1 is accepted).

**Stage 1. Width as a state, normal flow.** *Closed 2026-11-27 (4eb7d16, a1c24be; `analysis-stage1-width-state/`).
The test river is gravel only; no sand river is in the test file yet.*
- Build: $b$ as a fourth unknown per cell beside $z_t$, $z_f$, $h$; the width equation $\dot b = W - N$ (design
  Sect. 6) inside the Newton system, backward Euler; the sediment of a changing width, $(1-\lambda_p) H \dot b$, in
  the channel's balance; $b \le B$. Inputs: `Xi` and `k_w` required, `k_n` optional with default $8\,\Xi$. The
  per-step width update outside the solve is not an option (it was unstable; `FRAME.md`, negative results).
- Tests, with what each reads:
  1. Conservation of bed material over a step with the width changing: stored volume against boundary fluxes.
  2. No change at a steady state that is started at the width equation's own equilibrium: $z_t$, $z_f$, $b$.
  3. Step change of discharge: the width relaxes with the time $T_w = b H / (2 m h\,k_w \tau_c)$ of the design;
     read from $b(t)$.
  4. Below both thresholds the width does not change: $b$ in a cell with the stress set low.
  5. Stage 0's guard, now strict.
- Needs from AW before it starts: D2 (which form of the noncohesive widening law, if any default mapping from
  OTTAR is offered; not needed if `k_w` is simply a required number).

**Stage 2. The benchmark against the base models.** *Run 2026-11-27 (4038dc4, 70114e8, db1a23d): steady states and transients pass on
gravel and sand, except sand with supply doubled at steps of 1 to 25 yr, where the head channel fills: that case
is stage 3's (`analysis-stage2-benchmark/README.md`). Closed 2026-11-27 (AW: "Okay, sounds good").*
- Build: nothing in the solver. A benchmark script and tests.
- Tests: steady normal flow, and a transient after a change of supply, dynamic against base, in the limit of fast
  exchange and fast widening. Reads: the profile (mean elevation), the width, the bank height against the flow
  depth.
- The width will not equal the closure's exactly (risk 1). The test compares it with the offset predicted from
  $\dot\zeta / U_w$, and shows the offset vanishing as $k_w$ grows.
- Report to AW: the size of the offset for field values of $\Xi$, and whether the default $k_n = 8\,\Xi$ survives it
  (D3).

**Stage 3. A channel that closes.** *In progress 2026-11-27 (3101596, 7f14146, eaaa9a9, then 29f22aa and 93dd6df):
the notch and AW's arrival rule (Rouse profile) are in; `analysis-stage3-closing/README.md` lists what is open.
2026-11-28 (dc10873): sediment crosses each face at the capacity of the section there (AW's proposal), which removes
the alternation of filled and channel cells at weak exchange; `analysis-face-sections/README.md` lists what is open.* *The order of work below is replaced by Sect. 8 of `NOTE-filling-channel.md`
(2026-11-27), which adds the sand head channel at full exchange as a test case and the equilibrium test that
decides which closed cells may reopen.*
- This is the closing half of AW's seed channel (2026-11-27); stage 5 is the reopening half.
- What is known (`analysis-weak-exchange/README.md`, correction): at steps of 0.02 yr the solver as committed closes
  the head cell in finite time, with every step converging. It fails at steps long enough to span the closure, and
  at one later step (0.28 yr in that run) whose cause is not found.
- Work, in this order:
  1. Find what fails at that later step, on the stage-1 solver. Diagnosis before any change.
  2. The closed state as a state of the solve: the lower bound on bank height, one grain (either the floodplain
     balance holds or the bank height is at its bound). A cell at the bound is the seed itself: one grain deep and
     two grains wide, with the rest of the valley one surface. The sediment of that change of width goes through
     stage 1's width term, so it is conserved.
  3. Step control that knows about closure: short steps while a cell is closing, long steps otherwise. If that is
     not enough for long runs, the fallback is to choose which cells end a step closed and solve with them held
     there, then check the choice (an active-set iteration; not tried).
- Tests: the cases that fail in the sweep of `analysis-weak-exchange/` run to the end; zero exchange on
  aggradation gives "channel first, then floodplain"; conservation across the bound; the cost of a run in which
  cells close, in solver steps, against the same run at full exchange.

**Stage 4. Backwater.**
- Build: nothing new expected; the solver already takes a water level.
- Tests: a raised water level. The channel fills from the head of the backwater; the width holds where the stress is
  below threshold and keeps its equilibrium upstream; the channel does not turn narrow and deep (reads: $b$ and
  $H$ in the ponded reach against their starting values); conservation.
- Comparison for the record: the same case in the existing GRLP with a backwater, to show the error that
  motivated the split.

**Stage 5. The seed and a channel that forms anew.**
- Build: growth from the seed (stage 3) at 2:1; then widening under stage 1's law.
- Tests: a filled cell steepens as a sheet and reopens from the seed; a lake stays filled; the result's sensitivity
  to the seed's size (one grain against ten).
- Needs from AW before it starts: D4 (the resistance law for the seed, risk 3) and D5 (sand, which has no threshold
  of motion).
- Not designed yet: how the channelized phase ends (backfilling; design hole 8).

**Stage 6. After the single reach.** Confluences (design hole 11); the research network; then the queued projects
(the non-erodible bed with an exponential taper; BDF2 at a bound).

## 6. Risks known before building

1. **The width equilibrium is not the closure's when $k_n = 8\,\Xi$.** At the balance $W = N$ the bank stress sits
   above its threshold by the fraction $\dot\zeta / U_w$ (migration rate over the bank retreat rate at twice
   threshold), so the channel is narrower than the base model's. For the gravel test river at continuous bankfull
   flow (`analysis-width-equilibrium-offset/offset_output.txt`; first order, from the design's table):

   | $\Xi$ | $k_w$ for a 1-yr widening time | noncohesive, $k_E = 3.4\times10^{-3}$ | noncohesive, $k_E = 1$ |
   |---|---|---|---|
   | 1 | 77.8 | 5.356 | 0.01821 |
   | 0.15 | 11.67 | 0.8034 | 0.002731 |
   | 0.0545 | 4.24 | 0.2919 | 0.0009923 |
   | 0.0344 | 2.676 | 0.1842 | 0.0006263 |

   Values near or above 1 mean that the narrowing default overwhelms the widening and the first-order estimate
   itself no longer holds. So the return to GRLP is a limit in two coefficients, not in $\Xi$ alone, and the
   default $k_n = 8\,\Xi$ is safe only with fast widening. Stage 2 measures this.
2. **The stall at a filling channel** (narrowed 2026-11-27: at steps of 0.02 yr the solver as committed closes the
   head cell in finite time, every step converging; the failure is at steps that span the closure, and at one later
   step whose cause is not found; `analysis-weak-exchange/README.md`, correction). A filling channel loses capacity as it fills, and Newton's line search
   stalls before any cell reaches the bound. Giving the filled state an equation is necessary and was not
   sufficient in the one trial. Candidates if stage 3 meets it again, none tried: a smoothed bound; a continuation
   in the step; a different globalization of the Newton iteration. Whether the width as a state helps or hurts here
   is not known.
3. **The seed under the hydraulic-radius option.** With depth setting the stress, a one-grain seed reaches the
   threshold of motion at 0.799 of the sheet's slope; with the hydraulic radius of a 2:1 slot it needs 2.016 times
   the sheet's slope (`analysis-seed-channel/`).
4. **Sand.** The narrowing law for sand rests on the transport law chosen for $\Delta q_s$, and suspended-load
   narrowing is not in the model.
5. **Four unknowns per cell** and a stiffer system (the widening time for noncohesive gravel is days). Step
   control exists; its behavior with the width in the system is not known.

## 7. Decisions for AW, each at the stage that needs it

| | Decision | Needed before |
|---|---|---|
| D1 | One dynamic solver; GRLP with a backwater kept and marked, not rebuilt (Sect. 3) | stage 0 |
| D2 | Whether to offer OTTAR's noncohesive mapping for `k_w`, and in which form (code or manuscript) | stage 1, only if a mapping is offered |
| D3 | Whether $k_n = 8\,\Xi$ stays the default once stage 2 has measured the offset | end of stage 2 |
| D4 | Resistance law for the seed | stage 5 |
| D5 | The trigger for sand | stage 5 |

Only D1 stands before the start, and the build proceeds on it as proposed (Sect. 3).

## 8. What this plan leaves parked

Fines and lakes filling with suspended load; more field values of $\Xi$; the scoping numbers; engineered width in
the dynamic solver; supercritical flow.

**Fines (AW, 2026-11-27).** "Neither our gravel nor our sandbed approach include fine-grained sediment that can
form floodplains. This is another component that I've been working in with GRLP, but have not gotten all the way
done with yet." Consequence for this build: the floodplain here is built of bed material alone, so any result on
how fast a floodplain keeps up with an aggrading channel (bank height during aggradation, whether a channel fills)
is for a floodplain without its main building material. AW's GRLP work on fines is the place to start from when
this is taken up.

**Put away for later (AW, 2026-11-27): the convergence variable.** "It might be good to see whether the right
convergence variable is a length, is a dimensionless ratio, is a rate, is a rate of that dimensionless ratio." As
built, every residual is a length with one tolerance (1e-6 m), and the width residual is scaled by `1 + dt/T_w`.
To examine when the solver is stable enough to compare the candidates: a length; a ratio (to depth, width or bank
height); a rate (the residual over the step); the rate of the ratio. The test of a candidate is whether one
tolerance means the same thing across rivers, step lengths and bank response times.

## 9. Rules of work for this build

1. One stage at a time, closed before the next opens. A stage is closed when its tests pass, each has been shown
   to fail without the code it tests, the whole suite is green, `FRAME.md` is current, and AW has a short report.
2. One commit per logical change, local only.
3. Before a test is written: the quantity the code touches, the quantity the test reads, and whether they are the
   same object.
4. A small executable trial before each design choice inside a stage; a result that surprises is followed before
   the plan is.
5. Any threshold, tolerance or default that AW did not ask for is stated to him as a proposal.
6. A failure is diagnosed (inputs, situation, machinery, instrument) before it is fixed.

## 10. First actions on AW's word

1. Create `feature/dynamic-width`; run the suite to confirm the starting state (194 tests at 8531444).
2. Stage 0: the guard test, expected to fail in the two places of Sect. 2; the note of D1.
3. Stage 1, first trial: the width equation alone on one cell at fixed flow, to see its equilibrium and its
   widening time before it enters the Newton system.
