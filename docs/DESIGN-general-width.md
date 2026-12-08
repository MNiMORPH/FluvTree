# DESIGN: channel width, valley width, and a finite-volume solver for confined rivers

Status: **agreed with AW, 2026-11-26; project 1 (width) built on this branch, projects 2-4 to come (Sect. 7).** Branch `feature/general-width`, from `main` at
ad1936d. This note is the plan the edits follow. Terms follow `DESIGN-structure-and-naming.md`: a *closure* is the
physics, a *solver* is the numerics, a *process* composes the two on the network.

## 1. Why

A river cannot be wider than its valley. GRLP and SRLP let the channel take its self-formed width everywhere; where
that width exceeds the valley width the flow is in fact wall-bound, deeper, and carries a different sediment load.
The branch `feature/valley-wall-width` (frozen) added this for the sand-bed river alone, inside `DiffusionSolver`.
Here it becomes general across closures, with the physics kept in the closures.

## 2. Roles

**General code owns the widths, and no physics.**

- Valley width `B`: a known network field. It sets sediment storage in the Exner balance, and it confines the channel.
  A later process may change it in time.
- Channel width `b`: a separate network field, written every step.
- Selection of `b`, in one place: (1) an imposed channel width where one is given; (2) otherwise the width the closure
  proposes, limited to `B`; (3) otherwise `B`.
- `wall_bound`: a per-face flag, true where `b` has reached `B`. Processes that widen a valley can read it.

**Each closure (gravel, sand, bedrock) keeps all of its physics** – flow resistance, the transport or erosion law, the
bank condition, thresholds – and answers two questions:

1. What is your rate at discharge `Q`, channel width `b`, and friction slope `S_f`?
2. What width would you form on your own at `Q` and `S_f`? (A closure with no self-forming theory answers "none".)

A closure never reads `B` or the bed elevation, and never limits a width.

## 3. The switch: `valley_confined`

`valley_confined=True` is the default: every river honors its valley width. `valley_confined=False` returns to the
GRLP and SRLP behavior and issues one warning when the process is set up, in AW's wording (2026-11-26): all
long-profile evolution will be calculated using a self-formed river hydraulic geometry, even where it exceeds the
valley width; no check will be made. Accordingly the unconfined processes write no `b` and compare nothing with `B`. `B` is never set to infinity to mean "no walls",
because `B` is also the storage width.

Consequences of the default:

- results change wherever the self-formed width exceeds `B`;
- the GRLP and SRLP bit-for-bit benchmarks run with `valley_confined=False`;
- a gravel-bed river needs a grain size `D` (the self-formed width depends on it). With no `D` and the switch on,
  the code stops with an error that says to supply `D` or to set `valley_confined=False`.

## 4. Two solvers under one base

- `DiffusionSolver` (existing; its numerics are unchanged): the finite-difference solution of the Exner equation
  with the power law `Q_s = k_Qs I Q S**p` substituted and expanded, the equation behind the analytical solutions of
  GRLP and SRLP. It reproduces GRLP and SRLP (their analytical solutions are not yet ported to FluvTree as tests;
  `GRLP-parity-and-gaps.md`, Sect. C), and it serves `valley_confined=False`. Its coefficients assume one exponent, a flux linear in `Q`, and normal flow.
- `FiniteVolumeSolver` (new): the Exner balance in conservative (flux) form. Each node is a cell; each face between
  cells carries one sediment flux from the closure; a cell changes by what crosses its faces. It takes any closure and
  any mix of self-formed and wall-bound faces.
- A shared base holds what is common: network indexing, storage on `B`, BDF2 time stepping, sources, boundary data.

Whether `DiffusionSolver` is renamed to pair with `FiniteVolumeSolver` is open (AW's call; the name is locked and on
`origin/main`).

**One nonlinear method.** For every cell the residual is the mass imbalance: storage change minus net face flux.
`FiniteVolumeSolver` drives it to zero by Newton iteration with damping. Each face flux is linearized by its tangent,
`F + (dF/dS)(S - S*)`, which couples the same two nodes as before. `DiffusionSolver` already carries the tangent's
factor `p` (the `2p` in its stencil) from differentiating `S**p` exactly; this extends the same idea to a general flux.
Every nonlinearity – slope exponent, the switch between self-formed and wall-bound, a transport threshold, cover over
a bedrock floor, later backwater – enters through the flux function and its derivative. General code obtains the
derivative from the closure's rate at a perturbed slope; a closure may supply an analytic one.

The assembly is vectorized: face index arrays are built once, and no Python loop runs over faces.

## 5. Backwater, as a guide now

Backwater is not built here, but three choices keep the door open:

1. closures receive a hydraulic state (`Q`, `b`, friction slope), not the bed; normal flow is the case in which the
   friction slope equals the bed slope;
2. a hydraulics step sits between the geometry and the closures, with normal flow as its only implementation;
3. flow resistance (Manning for sand, Manning–Strickler for gravel) is written once, as the friction closure the
   naming spec anticipates, and the transport closure uses it.

`DiffusionSolver` cannot take backwater; `FiniteVolumeSolver` is the class that grows.

Downstream boundary under backwater (AW, 2026-11-26). Two quantities, with different jobs: the bed elevation at base
level (`z_bl`, required, as now) closes the sediment balance; a water-surface elevation closes the flow. The water
level is optional and must lie above the bed. With none given, the outlet is at normal depth and a warning is issued;
the string `"normal"` selects normal depth on purpose and silences the warning. A water level given while backwater
is off is ignored, with a warning. Project order: backwater before the non-erodible bed; the research runs wait.

### 5a. Backwater as built (branch `feature/backwater`, 2026-11-26)

`fluvtree.hydraulics.GraduallyVariedFlow`, passed to `FiniteVolumeSolver` as `hydraulics`, or switched on at the
process level with `backwater=True` and `water_level` (an elevation at base level, or `"normal"`).

- **Method.** The standard step method: between each cross-section (node) and the next one downstream the energy
  head `z + h + u**2 / 2g` falls by the mean of the two friction slopes times the channel length. Subcritical flow,
  anchored at the outlet. A tributary's last section steps down to the trunk's first section like any other pair, so
  the branches at a junction share the water surface of the trunk section below them.
- **The closure gives the resistance.** `friction_slope_fixed_width(Q, h, b)` (Manning for sand, Manning–Strickler
  for gravel) where the width is given; `friction_slope_self_formed(h)` where the channel is self-formed, whose banks
  stay at their threshold so that `h S_f` is fixed (AW's rule for the self-formed width under backwater).
- **The bed and the water surface are solved together** (AW, 2026-11-26: the evolving bed must feed back into the
  water-surface slopes within the iteration). The depths are unknowns beside the bed elevations; the sediment balance
  of every cell and the step equation of every node form one sparse system, solved by the same damped Newton
  iteration. A first version re-solved the profile inside each residual with a Jacobian that knew only the local bed
  slope; it stalled at an imbalance of 2.5 m on the first test and was replaced.
- **Sediment leaves each cell at the transport capacity of its own section.** A flux taken from the energy slope
  between two sections does not feel a bed that is high at one node and low at the next, and the bed grew a
  node-to-node sawtooth (7 % of the bed change far upstream of a backwater). The capacity at the section feels the
  depth there and planes it off.
- **Checks** (`tests/test_backwater.py`): uniform flow recovered to 1e-9; an M1 curve behind a water level of three
  normal depths against an independent integration of `dh/dx = (S0 - S_f) / (1 - Fr**2)`, with errors of 2.1e-3,
  5.2e-4 and 1.3e-4 m at node spacings of 4, 2 and 1 km (second order); conservation to 1e-8; the normal-flow steady
  state.

**Known limit: the switch between self-formed and wall-bound sections.** The flux has a kink there, and the damped
iteration crawls across it. Measured on a 400-km sand reach, 5-yr steps onto a newly raised water level:

| sections | 1-km nodes | 500-m nodes | 250-m nodes |
|---|---|---|---|
| engineered width (no switch) | 5 to 8 iterations | 5 to 8 | 5 to 9 |
| self-formed in a 1,500-m valley (switching) | 23 to 37 | 49 to 50, 3 of 4 steps unconverged | 50, all 4 unconverged |
| the same with a smooth switch (below) | – | 5 to 7 | 5 to 7 |

A smooth minimum of the self-formed and valley widths, `b = (b_self**-k + B**-k)**(-1/k)` with `k = 20`, tried and
not kept, restores 5 to 7 iterations at every spacing. It changes the answer: the bed at x = 300 km after 20 yr is
18.6217 m against 18.7227 m with the sharp switch (201 nodes). `k` is a modeling choice, so it is AW's to make.

**Cell-scale averaging of the switch (AW's proposal, 2026-11-26; built).** The self-formed width varies linearly
across a grid cell, so the cell that holds the place where the channel meets its walls is partly wall-bound; its width
is the cell's mean of `min(b_self, B)` (`fluvtree.width.mean_excess`), which has a continuous first derivative and
returns to the sharp switch as the cell shrinks. It is an arithmetic mean, kept as a good default (AW): a convenient
choice, not a principled one, since the hydraulics and the sediment transport weight the width differently. A
harmonic or other mean would differ at second order in the variation of width across one cell, which here is a few
meters in 1,500 m. It does **not** cure
the slow convergence. Measured on the same case (8 steps each):

| | dt 5 yr | dt 1 yr | dt 0.2 yr |
|---|---|---|---|
| 2-km nodes, sharp | 8 to 20 iterations | 4 to 6 | 2 to 3 |
| 2-km nodes, cell average | 9 to 15 | 5 to 8 | 3 to 4 |
| 500-m nodes, sharp | 37 to 50, 3 steps unconverged | 11 to 25 | 4 to 6 |
| 500-m nodes, cell average | 25 to 50, 3 unconverged | 13 to 22 | 5 to 6 |

Only one node is in transition at a time, with a half-range of a few meters, while one Newton step moves the
self-formed width at that node by far more. What controls convergence is how many cells the transition point crosses
in one time step: both versions converge quickly once the step is short enough that it crosses about one. The remedy
that follows is control of the step size, not more smoothing.

**Step-size control (built; AW, 2026-11-26: one trial linear solve).** `FiniteVolumeSolver.evolve(...,
step_control=True)`, the default. Each `dt` asked for may be covered in several shorter steps; the time advanced is
always `dt`.

- With `hydraulics`, one trial linear solve (a single undamped Newton iterate) at the start of each step shows how
  many sections would change between self-formed and wall-bound over it, and the step is shortened in proportion so
  that the transition crosses about one cell (`transition_cells_per_step = 1`).
- A step that does not converge is retaken at half its length (up to `max_step_halvings = 12` times).
- A step grows by at most 10 % over the one before it (`max_step_growth = 1.1`, from the one case in
  `ISSUE-bdf2-overshoot.md`; provisional).

Measured on the same case, 8 calls of 5 yr each:

| nodes | steps taken per 5 yr | iterations per step | unconverged | bed at x = 300 km after 40 yr |
|---|---|---|---|---|
| 2 km | 7 to 13 | 3 to 4 | 0 | 19.8592 m |
| 500 m | 15 to 38 | 4 to 5 | 0 | 19.6969 m |
| 250 m | 24 to 79 | 3 to 6 | 0 | 19.6701 m |
| 250 m, one step per call | 1 | up to 50 | 8 warnings | 16.7604 m |

The number of steps grows as the grid is refined, which is the cost of following a moving transition on a fine grid;
the answers converge (differences of 0.162 m, then 0.027 m). The growth limit also removes the overshoot of the one
case in `ISSUE-bdf2-overshoot.md` (time steps asked for growing by 1.3 per call): it is a guard, and the floor case
there is still open.

**A consequence of the self-formed rule in standing water, for AW.** With the banks held at threshold, a self-formed
channel in deep water becomes narrow and keeps carrying sediment. Before any deposition, behind water three normal
depths deep, the outlet section is 487.7 m wide in a 1,500-m valley and passes 22.7 % of the supply; at 10 normal
depths, 118.7 m and 8.26 %; at 30, 32.8 m and 3.30 %. A lake would be expected to hold all of the bed material and to
fill its valley from wall to wall. Whether standing water should switch a section to the valley width is open
(`ENHANCEMENT-lakes-and-fine-sediment.md`).

## 6. Closures

- **Gravel**, fixed width: Wickert and Schildgen (2019), Sect. 2.2.
  `tau*_b = 0.17**0.6 Q**(3/5) S**(7/10) / (R g**(3/10) D**(9/10) b**(3/5))`,
  `Q_s = b phi (R g)**0.5 D**1.5 (tau*_b - tau*_c)**1.5`, zero at or below threshold. The coefficient is
  `0.17**0.6`, not the printed 0.345, so that the flux equals the threshold-width flux exactly at the threshold width
  (checked 2026-11-26: ratio 1.000000, against 0.990689 with 0.345).
- **Sand**, fixed width: Engelund–Hansen with Manning, `Q_s = k_w Q**1.7 b**-0.7 S**1.65`, as derived on the frozen
  branch.
- **Bedrock**: stream power has no width in it and is unchanged.

## 7. Order of work

Four projects, in AW's order (2026-11-26). Each comes with its tests, and each test is shown to fail without the code
it tests.

1. **Width** (this branch). Done: (a) width selection, `fluvtree.width`; (b) `FiniteVolumeSolver` on
   `LongProfileSolver` (vectorized, damped Newton); (c) gravel and (d) sand fixed-width rates; (e) `valley_confined` through
   `GravelBed`, `SandBed` and `DiffusionProcess`, with its warning and the grain-size error; (f) `DiffusionSolver` moved onto
   `LongProfileSolver` (a pure move, guarded by the comparisons with GRLP and SRLP); (g) a face with `Q = 0` carries
   nothing, and a warning where such a segment joins one with flow; (i) README, changelog, naming spec, architecture
   note and parity addendum. In hand: (h) example runs with a confined gravel-bed river (`examples/gravel_confined/`).
2. **Backwater hydraulics, as an option.** Built on the branch `feature/backwater` (Sect. 5a), with one known limit
   and one physics question for AW, both stated there.
3. **The non-erodible bed.** `FixedBed` from placeholder to working code: an exponential taper of the transport
   capacity as the cover above the bedrock thins, with the general concept stated and a note on how to make it more
   realistic (Sect. 10).
4. **BDF2 at the floor.** The time-stepping undershoot reported in the frozen branch's handoff. A note first; raise it
   as an issue when it appears on `main`.

The hanging-junction divergence from the frozen branch's handoff is addressed in two places: the Newton method in
project 1, and the limit of a cell's outflow to the sediment above its floor in project 3.

## 8. Checks

- Identity: fixed-width rate at the self-formed width equals the power-law rate, for every closure.
- Analytical: uniform slope for an imposed supply; the threshold slope of Wickert and Schildgen (2019), Eq. 42, for
  zero supply (gravel).
- Conservation: storage change against boundary fluxes, on single reaches and confluences.
- Agreement of the two solvers on a self-formed river (1,600 nodes, sand, 22 steps of 5 yr, measured 2026-11-26):
  nodes 100 onward agree to 8.2e-13 m; the first 20 differ by up to 0.090 m while the profile adjusts, because the head
  supply is applied differently (a flux into the first cell here; a ghost-node slope in `DiffusionSolver`). Steady
  states are the same. The finite-volume form conserves the supplied flux exactly; no change is planned.
- Parity with `feature/valley-wall-width` (4a7b93a, `width_mode="capped"`), measured 2026-11-26 over 20 steps of
  3e9 s: a single reach switching regime, max difference 4.7e-11 m against 79 m of bed change; a confluence network,
  2.4e-12 m against 12 m. Parity on the research network waits for the bedrock floor (project 3).
- Speed (1,600 nodes, 5-yr steps): 3.24 ms per step for `FiniteVolumeSolver` (to 1e-6 m imbalance, about 2 Newton
  iterations) against 30.55 ms for `DiffusionSolver` (Picard to 1e-9 m change, Python-loop assembly).

## 9. Open

- Rename of `DiffusionSolver` (Sect. 4).
- Decided (AW 2026-11-26): the imposed channel-width field is `b_engineered`. It is not the valley width: it is for
  a channel whose width is set from outside, narrower than or equal to its valley.
- The Newton tolerance defaults to 1e-6 m of bed (my choice; AW to confirm). The imbalance cannot go below rounding
  on the fluxes, about 1e-13 of the sediment a cell passes on in a step: 1e-9 m is unreachable at 50-yr steps on
  1-km cells of a large sand river.
- Gravel attrition (Sternberg fining) under confinement: its sink is written for the self-formed flux, so for now it is
  refused with `valley_confined=True`.
- Documentation found out of date while writing the 2026-11-26 additions, and left as it was:
  `fluvtree-engine-architecture.md` (status "to be built"; the process interface shown as `step(self, G, dt)` where the
  code has `step(dt, nt=1)`; "Tier 2 is worth factoring out of GRLP eventually"; the door-1 table row);
  `DESIGN-structure-and-naming.md` (`generate/` marked "planned" though it exists; the `processes/` line omits
  `DiffusionProcess`; the solver bullet names Picard only); `examples/whitewater/ww_scenario.py` builds
  `DiffusionSolver` directly, so it stays unconfined and issues no warning.
- Per-head sediment supply (the frozen branch's handoff asks for it); `Q_s_0` is still one value for all heads.
- An imposed width wider than the valley raises an error (my choice in `fluvtree.width`; AW to confirm).
- A baseline discharge for switched-off tributaries (AW: local runoff, never zero); a warning where a segment with
  `Q = 0` joins one with `Q > 0`.
- The time-stepping remedy for the BDF2 undershoot.
- Under backwater, decided (AW 2026-11-26): the branches at a junction share one water-surface elevation (not energy
  head). Flow is taken as subcritical, with mean velocities near 1 m/s that differ little between branches, so the
  velocity heads are small. Supercritical flow and significant waterfalls are not treated; that may return with
  bedrock rivers in general. (Also decided, AW 2026-11-26: a self-formed channel still sets
  its width by its applied bank shear stress against the critical shear stress needed to mobilize the bank material.
  Under backwater that stress comes from the depth and friction slope of the varied flow, so the width proposal is
  made from the hydraulic state and not from `Q` and bed slope alone.)
- Carried from `DESIGN-master-equation-capped-width.md` (its own branch): closure naming; the `SandClosure` docstring
  on grain-threshold versus mud banks.

## 10. Notes for the non-erodible bed (project 3)

To begin with: one exponential taper, capacity times `1 - exp(-h/H)`, where `h` is the cover above the bedrock and `H`
a relief scale. The concept: a bedrock surface is rough, so as the cover thins some bedrock is exposed while pools of
sediment remain, and the approach to a bare bed is gradual. The sub-bed surface is not represented explicitly.

Towards more realism later:

- the taper is the fraction of the bed still covered at a mean cover `h`, that is, the cumulative distribution of
  bedrock-surface height within a cell; a measured distribution could replace the exponential;
- `H` is relief within a cell; relief between cells belongs in the floor elevation itself;
- at steady state the covered fraction equals supply over capacity, the partial-cover relation of the bedrock-river
  literature (Sklar and Dietrich, 2004; Turowski et al., 2007; Zhang et al., 2015: to be verified against the papers
  before citing);
- one minus the covered fraction is the exposed fraction that a tools-and-cover erosion law needs
  (`ENHANCEMENT-mechanistic-bedrock-erosion.md`).
