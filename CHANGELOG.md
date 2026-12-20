# Changelog

All notable changes to FluvTree are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added
- `ShortReachNormalOutletWarning` (`fluvtree.hydraulics`, `fluvtree.processes`):
  with backwater, at the first step, where a self-formed channel above a
  `"normal"` outlet is shorter than one backwater length (normal depth over bed
  slope at the outlet). Such a reach cycles instead of settling
  (`docs/analysis-backwater-outlet-warning/NOTES.md`). No result changes.
- `width_mode` with `backwater=True` (before, refused). Both values are rules
  the backwater solver already applies, so they name it rather than add to it:
  `"capped"` is its default (the self-formed width at the friction slope of the
  varied flow, limited by the valley), and `"valley"` runs it with the
  closure's self-formed width switched off, so the channel fills the valley
  (bit-identical to `b_engineered = B`). Solved by Newton on the
  `FiniteVolumeSolver` (no `niter` or `gravel_attrition`). At normal depth on a
  uniform reach the steady beds agree with the `DiffusionSolver`'s width modes
  to 1e-5 m or better against 10.1 m of change
  (`docs/analysis-backwater-width-mode/NOTES.md`). `width_mode` with
  `floodplain=True` stays refused, and its error now says why.
- Backwater on GRLP's and SRLP's own channel: `GravelBed` and `SandBed` with
  `valley_confined=False, backwater=True` (before, refused with "backwater
  needs valley_confined=True"). The process runs the
  `FiniteVolumeSolver(valley_confined=False)` with `GraduallyVariedFlow`: bed
  and depths in one Newton solve, every section taking the self-formed width
  at its own friction slope (banks at threshold, `h S_f` fixed), with no valley
  to limit it. At normal depth it is the unconfined normal-flow channel
  (section values within 4e-15 of the closure's). In a backwater the width
  narrows as `h**(-7/6)`, finite at every finite depth: 5 % of the upstream
  width at 13 normal depths in the gravel test. Rock under the alluvium
  (`rock_K`) works with it as well. Refused with it: `floodplain`,
  `hydraulic_radius`, `niter`, `gravel_attrition`, and a gravel-bed river
  without `D`. `docs/analysis-backwater-unconfined/NOTES.md`.
- GRLP and SRLP on the hydraulic radius: `GravelBed` and `SandBed` with
  `valley_confined=False, hydraulic_radius=True` (before, refused). The
  self-formed channel everywhere, its banks holding the hydraulic radius in
  place of the depth, so the transport is no longer a power law in the slope;
  solved by Newton on the `FiniteVolumeSolver(valley_confined=False)` in place
  of Picard on the `DiffusionSolver` (no `niter` or `gravel_attrition`). At
  300 m^3/s the sand reach's steady slope is 1.38e-4 against 9.66e-5 on the
  depth.
- Backwater on the hydraulic radius without a floodplain: `GravelBed` and
  `SandBed` with `backwater=True, hydraulic_radius=True` (before, refused
  unless `floodplain=True`). Each section is the self-formed channel at its
  depth, its banks holding the hydraulic radius at the threshold, limited by
  the valley width; slope and width are found together in closed form
  (`TransportClosure.self_formed_at_depth`), so the coupled Newton system
  keeps its unknowns. A section deeper than the deepest self-formed channel
  (the one at the discharge floor) keeps that channel's width (a proposal,
  `docs/analysis-backwater-hydraulic-radius/NOTES.md`). The default under
  backwater stays the depth. A wide, shallow reach approaches the backwater on
  the depth in proportion to `h / b`; a uniform reach with a normal outlet is
  normal flow on the hydraulic radius to 1e-15.
- Rock under the alluvium, in one implicit solve (door 3,
  `docs/DESIGN-coupled-implicit-engine.md`, `docs/analysis-door3/NOTES.md`).
  `SandBed`, `GravelBed` and `DiffusionProcess` take `rock_K` (scalar, per
  segment or a function of x; `0` is a fixed floor), `rock_m`, `floor_scale`
  (the cover scale H) and `rock_discharge`; the network carries the rock
  surface as the segment field `z_floor`. The `FiniteVolumeSolver` then solves
  the surface and the rock of every node together by Newton's method: the
  alluvium between them is conserved, each face passing the closure's flux
  times the cover `1 - exp(-h/H)` of its upstream cell, and the rock is cut at
  `K Q**m S exp(-h/H)` (n = 1), with `uplift` raising it. Eroded rock leaves as
  fines (AW, 2026-12-09). Bare rock is StreamPower (steady state to 9e-13 m;
  stepped as backward Euler, its sweep to 3e-14 m) and thick alluvium the
  solver without rock (4e-15 m). With `valley_confined=False` and rock, the
  process runs the `FiniteVolumeSolver(valley_confined=False)`, not the
  `DiffusionSolver`. `rock_K` may be reset between steps, as `StreamPower.K`.
  Normal flow only: no `backwater` or `width_mode` with rock.
- Rock is cut only where the surface runs downhill: the slope in the rock law
  is its positive part, rounded over a band of 0.01 H / dx by a quadratic (C1,
  exact outside it, the rounding of the relief floor). An adverse slope over
  ponded alluvium no longer raises rock.
- `rock_discharge`: the segment field that the rock law takes as its Q, such
  as drainage area `"A"` for a law fitted as `K A**m S`, so that the alluvium's
  closure keeps its own discharge. With area given as Q to both, a reach with
  slopes touching zero gave 96 non-convergence warnings in 100 steps; with the
  rock law on `"A"`, none.
- `FiniteVolumeSolver.evolve(base_level=f)` and the processes' `base_level`:
  base level as a function of time, taken at the end of each step. On a reach
  with falling base level the error against a fine reference falls by 4.0 per
  halving of the step, against 2.0 with a `z_bl` set between steps when that
  restarted BDF2 (it no longer does; below).
- Base level in time with backwater: `evolve(base_level=f)` with `hydraulics`,
  and the processes' `base_level` with `backwater=True`, without and with rock
  under the alluvium (before, refused: `NotImplementedError`). The water
  surface at base level goes with the bed there. Given as an elevation, it
  moves by what `z_bl` moves in each step, so that the depth of water at base
  level is held, and `water_surface_bl` is written to the network with `z_bl`;
  given as `"normal"`, the outlet is at normal depth for the bed slope to the
  moved base level. On a wall-bound reach with a normal outlet (normal depth
  everywhere), the bed after a fall of 0.1 m in 1000 yr is within 4.3e-4 m of
  the same run under normal flow, and within 4.3e-5 m where the fall takes
  10,000 yr. Runs with `base_level=None` are unchanged to the bit
  (`docs/analysis-backwater-base-level/NOTES.md`).
- `evolve(water_level=f)` with `hydraulics`, and a callable `water_level` on
  the processes: the water-surface elevation at base level as a function of
  time, a lake or a sea that rises and falls over the bed at base level,
  which is held or follows its own `base_level`. Taken at the end of each
  step and written to `water_surface_bl`.

### Changed
- Forcing set on the network between calls keeps the BDF2 history, so a
  coupler that sets base level, discharge or a source before every step (the
  BMI's `set_value`) keeps the scheme second order. The discharge, the valley
  width, a head's supply or slope, `z_bl`, the water surface at base level, the
  source and (with rock) the uplift and the rock law's discharge are read at a
  call and held over it: the forcing at the end of each step, as BDF2 takes it.
  Before, any change restarted BDF2, and a coupler got backward Euler at every
  step. On a sand reach with one forcing varying smoothly and set at `t + dt`
  before each call of one step, the error falls by 3.9-4.1 per halving of the
  step (2.0 before) on the `FiniteVolumeSolver` and the `DiffusionSolver`; a
  `z_bl` set so is `evolve(base_level=f)` to the bit
  (`docs/analysis-forcing-history/NOTES.md`). BDF2 still restarts where the
  problem changes: a bed changed by another process, base level moved in `x`,
  a node that gains or loses all its water (a branch switched on or off), and
  with rock a change of K. A jump in a forcing is now taken as if smooth: the
  error it leaves is first order in the step (a source switched on halfway
  through a run: 3.6e-3 m at 80 steps, against 7.3e-5 m with the restart).
- `DiffusionSolver`'s Newton iteration (`iteration="newton"`, and the retake under
  `"auto"`) is the shared engine's (`fluvtree.solvers.engine.newton`): it
  converges on the residual, as the largest equivalent bed change, instead of on
  the change of a full step, and the warning when it does not names that
  imbalance; the floor's lower bound is a projection of each trial and the line
  search is on the residual's 2-norm. Its fallback at the tapered floor
  re-solves from the step's start, converged or not, as the
  `FiniteVolumeSolver`'s does. The beds move by at most 6e-11 m on the measured
  cases (`docs/analysis-shared-engine/NOTES-three-changes.md`).

### Fixed
- `FiniteVolumeSolver`: a step more than 1 + sqrt(2) times the one before it
  (with `step_control=False`, or a `dt` changed between calls) is taken as
  backward Euler, as in the `DiffusionSolver`; variable-step BDF2 is not
  zero-stable beyond that ratio. A step 20 times the last had left a reach 3.66
  m below base level.
- `FiniteVolumeSolver` with rock: BDF2 could take the alluvium below the rock
  (to -27 m on a reach stripped to a fixed floor) and could leave such steps
  unconverged. A node that a BDF2 step leaves with h < 0 now has its alluvium
  row stepped as backward Euler, and the step is solved again from its start,
  as at the `DiffusionSolver`'s tapered floor; the thinnest alluvium on those
  runs is now -7e-14 m.
- `FiniteVolumeSolver` with rock: a change of the rock's K between steps
  restarts BDF2. Before, a K reset to 0 left the rock moving by a third of its
  last step. (A change of the uplift or of the rock law's discharge is forcing
  and keeps the history; above.)

### Known issues
- With rock, K is read once per step, at the rock of the step's start; a K
  that follows the rock unit at each node's current elevation inside the step
  is not done. Every step in which some node's K changes restarts BDF2.

## [0.1.0] - 2026-12-09

### Known issues
- `EvolvingChannelSolver`: a reach whose banks respond fast grows waves of
  width and bed that travel downstream (the twin-tributary case E, banks of
  0.07 yr: 6.40 +- 13.8i /yr, a period of about 0.44 yr). Widening puts bank
  material on the bed, the water surface barely follows, the channel
  shallows, and bank stress rises. Backward Euler damps the waves only for
  parts of a step longer than 2 Re(lambda) / |lambda|^2 (0.050 yr in case E),
  and they grow faster on finer grids; banks of 0.7 yr are stable. Steps must
  therefore be long enough to damp them. AW (2026-12-08) reads this as a real
  behavior of rivers, kept for the paper (`docs/NOTES-for-publication.md`),
  and FluvTree is to model the forced response across it: a stated minimum
  part length, a warning below it, and a switch to resolve the waves on
  purpose are planned (`docs/analysis-junction-mode/NOTES.md`).
- `EvolvingChannelSolver(flow_parts="two")`: two depths solve the same step
  at two nodes of a stripped tributary (case C, nodes 6 and 7), and the march
  can jump between them with the step length.
- The analysis scripts under `docs/` that predate the relief floor build the
  solver with its defaults; to reproduce their recorded outputs, pass
  `floodplain_relief=0`.
- Not in this version: the error-controlled part length
  (`feature/part-error`; on case E it resolved the waves above and landed
  0.8 to 1.1 m from the long-part answer) and the start at bankfull
  (`feature/bankfull-start`; to become the default after a rerun with the
  relief floor).

### Added
- `EvolvingChannelSolver(relief_floor=True)`, the relief floor, on by default
  (AW, 2026-12-08: "I believe that we found our answer in this relief floor";
  `docs/analysis-relief-floor/NOTES.md`): small-scale topography softens the
  forming of a channel, and its vertical scale is the floodplain's relief s.
  No cell is ever without a channel: the bank height is held at `H >= s` and
  the width at `b >= 20 s` (AW: "arbitrary but intentionally so"), both inside
  the Newton solve, rounded over a band of 1 % of each floor and exact outside
  it; a channel that fills stops at the floor, and none is erased or formed.
  On the twin-tributary case with one tributary stripped of its channel (31
  cells, 60 yr in 5-yr steps, s = 0.05 m), the stripped channels grow from
  the floor, their banks passing 10 s by the end of the first part (0.018 yr;
  the junction's by 0.35 yr) at every step length tried (1 to 256 parts per step), in place of births that
  moved with the step length (at 5-yr steps up to 34 yr later than at 256
  parts per step). The floor
  is not written for `width="fixed"`, `channel_blend`, or a valley narrower
  than about 20 s; these raise a ValueError that names `floodplain_relief=0`
  or `relief_floor=False`.
- `EvolvingChannelSolver(floodplain_relief=...)`: relief of the floodplain s
  in meters, its ground spread evenly from the bank top to 2 s above it, so
  that water leaves the channel only above the bank top (AW, 2026-12-08:
  "Ground above bank top makes sense"), and the vertical scale of the relief
  floor. Default 0.1 m (AW, 2026-12-08); `0` is a flat floodplain with no
  floor, the model before the floor to the bit. It was the private trial
  `_floodplain_relief`, whose ground was spread over the bank top plus and
  minus s: at bankfull half of it was wet, and it carried 55 % of the water of
  a Beaver-scale sand reach, which started half as wide as on a flat
  floodplain and stalled (`docs/analysis-relief-floor/NOTES.md`, P8 and P9).
  Known issue: the relief is not counted as bed material. The model conserves
  its own count, (1 - lambda_p) L (b z_t + (B - b) z_f) with z_f the bank top
  (`stored_volume`), but a width change moves a strip of bank H high, not
  H + s, so the ground's own volume drifts by s per unit of width change:
  7.687 m3 on the Beaver-scale reach over 2 yr, about 0.05 % of the bed
  material that left it (AW, 2026-12-08: left as it is).
  Known issue: with the relief and the floor off (`relief_floor=False`), a
  cell with no channel forms one at the scan's lowest bank, a hundredth of the
  depth of the water over it (1.8 mm under a sheet of 0.18 m on a gravel test
  reach, against 0.11 m with the ground over the bank top plus and minus s and
  0.09 m on a flat floodplain): with the ground above the bank top, every bank
  scanned has banks that retreat and widening no less than narrowing. The
  default floor forms no channel (AW, 2026-12-08: left as it is).
- `DiffusionSolver.step_weights` (read-only): the per-node time weights
  `(a, b, c)` of the last step, BDF2 or backward Euler node by node. BDF2
  conserves `a V^{n+1} - b V^n + c V^{n-1} = dt F`, not `V^{n+1} - V^n = dt F`,
  so a sediment budget kept from outside a run closes with them (on a test run
  with a restart and a tapered floor, to 1.2e-13 of the supply, where
  `V^N - V^0 = sum dt F` misses by 0.40 of it).
- `StreamPower(K=...)` and the n = 1 sweep (`fluvtree.solvers.advection`) take
  erodibility per node: a scalar, one value or node array per segment, or a
  function of `x`, the forms `uplift` takes. `StreamPower.K` may be reset
  between steps, so that K can follow the rock at each node's elevation.

### Changed
- `EvolvingChannelSolver`, the fitted friction weight (`solve_flow`'s default
  `friction_fit=10/3`; `_friction_fit`): its length is the decay length of the
  divided section's own energy row, e / s with e = dE/dh and s = -dS/dh
  (`_fit_length = "section"`; AW, 2026-12-08: "It sounds like 'section' is the
  more physical answer. Switch to using it."), in place of the channel's
  linearized backwater length (`"exact"`). In bank the two are one length; over
  the banks the step passes a departure of the depth from node to node damped
  and never turned over wherever e > 0 (by exp(-L s / e)), and where e falls to
  zero and below, just over the bank top of a wide floodplain, the weight is 1
  (damped where e > -L s / 2). Written for the plain and the scaled forms;
  with two flows the length stays `"exact"`. The stability floor splits its
  quadrature at every e = 0 and scans the depths just over each bank top. On the
  36 fixed-channel cases all 108 solves still reach one answer; the largest far
  errors are unchanged (0.0441, 0.0262, 0.0157 at 1,000, 100 and 10 m), while
  the far errors of the over-bank cases F_backwater, F_banks_fall and F_jump
  grow by 13 to 36 % (F_backwater at 1,000 m 0.0343 to 0.0422; F_break at 100 m
  1.4e-6 to 3.9e-6) and the narrowing valley's fall (0.0045 to 0.0026 at
  1,000 m). Runs without a fitted weight are unchanged bit for bit.
- One valley-wall cap for both long-profile solvers,
  `TransportClosure.width_and_flux_in_valley`: the channel width is the
  self-formed width limited to the valley width (or an imposed width), and the
  flux is the self-formed law where the channel keeps its own width, the
  fixed-width law at that width elsewhere. `DiffusionSolver(width_mode="capped")`
  (through `sediment_discharge_capped` and `effective_channel_width`) took the
  larger of the two fluxes, which with `hydraulic_radius=True` in a valley much
  narrower than the self-formed channel kept the self-formed flux (a channel
  wider than its valley); it now holds the channel at the walls. Without the
  hydraulic radius the diffusion width modes are unchanged bit for bit;
  `FiniteVolumeSolver` changes by rounding (at most 5.7e-14 m of bed in the
  runs checked), its self-formed faces now evaluating the self-formed law
  rather than the fixed-width law at the self-formed width.
- `EvolvingChannelSolver`: criticality is judged part by part. The
  supercritical flag (the warning before a step, the error messages, the
  `SupercriticalJunctionWarning`, and `solve_flow`'s `supercritical`) now
  reads the Froude numbers of the channel and of the floodplain, each of its
  own flow, and no longer the fall of the divided section's specific energy
  with depth, which reads as critical just over the banks where both parts are
  subcritical (at a Whitewater junction node 1 cm over its banks: channel 0.41,
  floodplain 0.22, the divided section "supercritical").
  `solve_flow` returns `froude_channel` and `froude_floodplain`, and `froude`
  is now the greater of the two (it was the whole section's mean velocity over
  sqrt(g A / T), with T the valley's width over the banks). The energy
  equation is unchanged.
- The n = 1 stream-power sweep solves each reach as one bidiagonal system
  (`scipy.linalg.solve_banded`) in place of a loop over nodes in Python: the
  same equations, results equal to 1e-12 m, about six times faster on a
  665-node reach.
- `EvolvingChannelSolver(max_parts=100)`: a step that has been taken in that
  many parts and is not done stops with the new `StepStalledError`
  (`fluvtree.solvers.evolving_channel`), which says how far it came, the
  length of part in use and how many solves failed. Before, a step whose
  solve converged only at very short lengths, or not at all, went on in
  up to 2**25 parts without an error. Of the 1,711 steps of the test suite
  96 % take one part and the most is 18. `max_parts=None`: no limit, as
  before.
- `EvolvingChannelSolver` with `width="fixed"`: a held channel that fills
  with bed material to the level of its floodplain stops the run with the new
  `ChannelFilledError` (`fluvtree.solvers.evolving_channel`), which names the
  node, says why (a known limit of a held channel with one grain size: a bed
  below its threshold of motion, or more load than the channel carries) and
  what changes it. Where the solve stops converging while a held channel is
  still filling (its banks forecast to be gone before the step ends, from
  the rate at which they fell over the last part that converged), the same
  error says so, with the bank height, the rate and the time left. Before,
  the step went on in thousands of ever shorter parts, or stopped with "does
  not converge at any length of step".
- `EvolvingChannelSolver`, with `stability_floor`: the floor's offset of the
  specific energy is zero at each node's depth of the solve before (at the
  top of its range where that depth lay in a range that the floor acts on),
  and no longer zero above every range. Flow outside the floor's ranges then
  has the energy of the solve without the floor: across a step in bank height
  on 10-m nodes the depth error falls from 0.103 to 0.0055, the error without
  the floor. A solve of the flow alone is repeated from its own answer until
  the depths stand.
- The face rule "law": the step from the cell above counts by the part of the
  node's discharge that the cell above carries, Q_u / Q_i, the rest of its
  weight going to the step to the cell below. Along a reach of one discharge
  nothing changes (to the bit); where water joins along a reach, the face
  below a wet cell whose upper neighbor dries stays finite and tends to the
  face of a head (the load at the face 0.98 of the cell's own at 1e-12 of the
  discharge above it, against 7,346 times before).
- **BREAKING: rivers honor their valley width by default.** `GravelBed`,
  `SandBed`, and `DiffusionProcess` take a new argument, `valley_confined`,
  which defaults to `True`: the channel takes its self-formed width until that
  would exceed the valley width `B`, where the flow becomes wall-bound and the
  closure's fixed-width transport law applies. Results change wherever the
  self-formed width exceeds `B`. `valley_confined=False` restores the previous
  behavior (that of GRLP and SRLP: the self-formed hydraulic geometry
  everywhere, with no check against the valley width) and issues an
  `UnconfinedValleyWarning` when the process is set up. Consequences of the new
  default:
  - A gravel-bed river needs a grain size `D`, because its self-formed width
    depends on it. `GravelBed()` with no `D` now raises a `ValueError` that
    says to supply `D` or to set `valley_confined=False`.
  - `niter` (a fixed number of Picard iterations) is unconfined-only; passing
    it with `valley_confined=True` raises a `ValueError`.
  - `gravel_attrition` (Sternberg downstream fining) is unconfined-only,
    because its sink is written for the flux of the self-formed channel;
    passing it with `valley_confined=True` raises a `NotImplementedError`.
  - The default `tol` is `1e-6` m when confined (the sediment imbalance of a
    cell, as the bed-elevation change that it would cause) and remains `1e-4` m
    when unconfined (the change in `z` between Picard iterates).
  - The confined processes use the new `FiniteVolumeSolver`; the unconfined
    ones use `DiffusionSolver`, as before.
- `DiffusionSolver` now inherits from the new base class `LongProfileSolver`,
  which holds the network access, the valley-storage geometry, and the BDF2
  history that both long-profile solvers share. This is a move of code; the
  comparisons against GRLP and SRLP guard it.
- A long-profile solver now warns where a segment with `Q = 0` joins a segment
  with `Q != 0`: the bed of the dry branch cannot follow the junction and may be
  left hanging above it.
- **Discharge, valley width and the head boundaries are read before every
  step.** All three solvers (finite-volume, diffusion, evolving channel) read
  the segment fields `Q` and `B` and each head's supply or slope from the
  network before each step, and rebuild what they derive from them (the
  discharge of every face, which faces are dry, shares at junctions, the head
  supply, the default storage geometry) where any has changed. A change is a
  step change at a step boundary; the step after it starts from the bed as it
  stands. Results where nothing changes are unchanged. Before, these were read
  once, when the solver was built. In the diffusion solver (GRLP's form) a
  supply and a head slope remain one boundary in two forms: a held supply is
  converted to the head slope that passes it, at each step with that step's
  discharge. With backwater hydraulics (the finite-volume solver with
  `hydraulics`, the evolving channel) a supply enters as a flux.
- **No flow, no change, as an outcome.** The evolving channel takes nodes with
  no discharge (it refused them before): each quantity of such a node's section
  is its limit as the discharge falls to zero (no velocity, friction slope,
  transport or exchange, no change of width), and its energy equation is depth
  zero with the water surface at the bed. Its bed, floodplain and width then do
  not change, with no switch or flag; a discharge of 1e-9 of its own gives the
  same beds. Water flowing into a node with none is a `ValueError`. The diffusion
  solver takes a node with no discharge as the same limit of its stencil. In the
  finite-volume and diffusion solvers the bed of a branch with no water keeps
  only the motion of the BDF2 history, a third of its last step's change in each
  step.
- A head given both a supply and a slope is overconstrained: the supply is
  used, and an `OverconstrainedHeadWarning` (`fluvtree.solvers.base`) names the
  head each time the solver reads it so. A junction whose discharge below
  differs from the sum of those arriving by more than 1e-12 of it is named by a
  `DischargeContinuityWarning`. Both are issued where the discharge or the
  heads are read and have changed (at construction, and before a step after a
  change).

### Fixed
- `EvolvingChannelSolver`: the floodplain's own Froude number with relief
  takes the standard hydraulic depth, wetted area over wetted top width (the
  wetted bands' mean depth), not the mean depth over the whole floodplain,
  with which it grew without bound at the onset of overbank flow (5.3 at
  1e-6 m over the bank top of a sand junction case, against 0.011 flat; now
  0.012) and called every node just over bankfull supercritical. It feeds the
  "supercritical" warning and output fields alone; flat floodplains are
  unchanged to the bit (`docs/analysis-relief-floor/NOTES.md`, P9).
- `DiffusionSolver.evolve` raises `NonFiniteBedError` when a step leaves the bed
  NaN or infinite, and writes nothing to the network; before, the bed was written
  as NaN with only a convergence warning. Met with gravel in `width_mode="valley"`
  where the flow over the valley is below the threshold of motion (the Newton
  retake's slope derivative is 0/0 on faces that carry nothing); the message says
  how many faces carried no sediment.
- `DiffusionSolver.evolve`: a step more than 1 + sqrt(2) times the one before it
  (`MAX_BDF2_STEP_RATIO`, the zero-stability limit of variable-step BDF2) is now
  taken as backward Euler, restarting BDF2. A single step 20 times the last had
  extrapolated the history term past base level (a reach eroding with no supply
  ended 1.25 m below it, 3.66 m with `width_mode="capped"`). Runs whose step ratios
  stay within the limit are unchanged bit for bit.
- `DiffusionSolver` on a tapered bedrock floor (`floor_scale`): BDF2 carried a
  node whose outflow had shut off below the floor by its history term (a starved
  reach ended 1.33 m below bedrock). A node that a BDF2 iterate leaves below its
  floor is now stepped as backward Euler for that step, which holds the bound at
  convergence; all other nodes stay BDF2, and runs in which no node undershoots
  are unchanged bit for bit.
- `DiffusionSolver` Newton steps (`iteration="newton"`, or a step that
  `"auto"` retakes) on a tapered floor now take the same node-local backward
  Euler: after a converged Newton solve, nodes that BDF2 left below the floor
  join the Euler set (which only grows) and Newton re-solves. Newton alone had
  left the hanging-junction test case 10.8 m below bedrock and the Moose
  Lake-Kettle case 18.7 m below; runs in which no Newton solve undershoots are
  unchanged bit for bit.

### Added
- `SupercriticalJunctionWarning` (`fluvtree.solvers.evolving_channel`): given
  once for each junction where a tributary arrives supercritical at a trunk
  that is supercritical at its first node. The trunk's first node is set by
  the reach below it and not by the arriving flow: a known limit (one node,
  30 % off in the case measured), which the warning states. The solve is not
  changed.
- `EvolvingChannelSolver`: the segment field `Q_of_h` [m3/s], the discharge
  that the depth `h` belongs to, written with the depth. Where the network's
  discharge is another, a step starts from the depth moved with it as normal
  flow's is, h (Q / Q_of_h)^(3/5), and not from a pond or a film that
  Newton's iteration cannot leave. The field is part of the state: a run
  taken up with `resume=True` carries it with `h`; without it the depth is
  taken as the present discharge's.
- The level offered from below is felt by its Froude number
  (docs/note-froude-fade; docs/analysis-section-below/NOTES.md). Where a
  reach ends on a water level (a level given at base level; with
  `junction="level"`, the trunk's water surface below each tributary), the
  section at its lower end feels the energy head E(h_L) - integral of
  (w(x) - x) dh over the range of depth above the offered depth h_L in which
  x = dE/dh < delta, and its friction slope is read at h_L + the integral of
  (1 - dw/dx) dh: in a rectangular channel at delta = 0, E(max(h_L, h_c)) at
  max(h_L, h_c), so that a level below critical depth is met by a control at
  critical depth and no longer drowns the reach (a tributary of 1.6 m2/s
  above a trunk 0.392 m deep feels 0.959 m, against 1.241 m before). The
  note's smoothing is the new argument
  `EvolvingChannelSolver(froude_fade_width=delta)` (default 0, the ideal form;
  w = (x + delta)**2 / (4 delta) inside the band |x| < delta). Results change
  only where the offered depth is below the subcritical branch (or in the
  band).
- One source and sink of bed material for every long-profile solver, held on
  the network: the segment fields `source` (a rate of rise of the whole valley
  floor [m/s], the field the older solvers already read), `channel_source`
  and `floodplain_source` (the thalweg alone, the floodplain alone) and
  `source_channel_fraction` (the share of `source` that goes to the channel;
  absent, it is shared by width and both surfaces rise alike), written by
  `RiverNetwork.set_source(rate, seg=None, channel_fraction=None)`,
  `set_channel_source` and `set_floodplain_source`, and read before every
  step. `fluvtree.common.rates.elevation_rate` turns a volume rate of grains
  into a rate of rise. The evolving channel solves them inside its step, in
  the balance of the whole cell and in that of the floodplain, with their
  partials in the Jacobian; `EvolvingChannelSolver.source_volume_rate()` is
  what they bring, so that the stored bed material changes by supplied -
  leaving + that. `EvolvingChannel` takes `uplift` and `source_sink` as
  `GravelBed` does (shared by width; not written to the network). The
  finite-volume and diffusion solvers keep `source`, `uplift` and
  `source_sink` as they were (results identical to the bit); they have one
  store, so `channel_source` and `floodplain_source` raise an
  `UnusedSourceWarning` once and are not used; a change of their static
  source between steps restarts BDF2, as a change of discharge does.
- `EvolvingChannelSolver(hydraulics_form="scaled")` (also through
  `EvolvingChannel`): the analytical form of the evolving channel's
  hydraulics, an option beside the plain form (`"plain"`, the default, which
  is unchanged). The section is written in the scaled depth `eta = h / h_ref`
  and `h_ref = (Q / (K b))**(3/5)`, the normal depth of a wide channel of the
  section's width at a friction slope of one, so that the discharge cancels
  out of every ratio before anything is evaluated: the friction slope
  `eta**(-10/3) / kappa**2`, the velocity `K h_ref**(2/3) / (eta (1 + a_f))`,
  the velocity head `h_ref Fr_ref**2 c_E / (2 eta**2)` with
  `Fr_ref**2 = K**2 h_ref**(1/3) / g`, the depth at a face, the critical
  depth and the fitted friction weight's `h / S`, each with a factor of the
  section's shape (`kappa`, `a_f`, `c_E`) that is exact over the banks and
  under Debord's drag. Where there is discharge the two forms are the same
  hydraulics and agree to rounding; where there is none (`h_ref = 0`) these
  quantities are finite as they stand, and the limits written in at
  `Q == 0` for them are not needed. The sediment transport, the exchange
  and its rate, and the energy row of a node with no discharge keep their
  limits (docs/analysis-scaled-depth/NOTES-analytical-form.md).
- A sediment supply of each channel head: the node field `Q_s_0` [m3/s],
  written by `RiverNetwork.set_Q_s_0(Q_s_0, head=None)` (one head segment, or
  every head), which also removes that head's slope `S0`, so that the head
  carries one of the two. The network-wide `Q_s_0` (`from_arrays(Q_s_0=...)`)
  stands, as before, for every head that has no supply of its own.
  `RiverNetwork.head_node(seg)` names the head at the top of a head segment.
  `from_arrays` takes either `S0` or `Q_s_0` (both now optional; `z_bl` and
  one of the two are required).
- `set_supply_from_slope(S0, head=None)` on `DiffusionProcess` (`GravelBed`,
  `SandBed`) and `EvolvingChannel`: converts a head slope to the sediment
  supply that it passes under normal flow at the head's present discharge (the
  solver's own conversion, `LongProfileSolver.supply_from_slope`), once, and
  writes it as that head's `Q_s_0`; the supply is then held as the discharge
  changes.
- Backwater on a channel with a flat floodplain:
  `fluvtree.hydraulics.CompoundChannelFlow` (the divided-channel method), or
  `backwater=True, floodplain=True` on `GravelBed` and `SandBed`
  (`floodplain_manning_n` optional). The water flows over the thalweg, one bank
  height below the valley floor `z`; only the channel's share of the discharge
  moves bed material; the channel's width and bank height are those of the
  initial bed, held fixed. Fields `thalweg`, `bank_height`, `overbank`,
  `Q_channel`. The hydraulic radius is available under backwater with it.
- Hydraulic radius in place of flow depth, as a closure option:
  `GravelClosure(..., hydraulic_radius=True)`, `SandClosure(..., hydraulic_radius=True)`
  (rectangular channel, `R_h = b h / (b + 2 h)`, in the flow resistance and the
  bed stress). The self-formed channel follows the hydraulic-radius correction
  of GRLP issue #20: the load is the wide-channel load times `f = R_h / h`, and
  no self-formed channel exists below `minimum_self_formed_discharge(S)`.
  `GravelBed` and `SandBed` take `hydraulic_radius`, on by default for a river
  confined by its valley under normal flow (**this changes confined results by
  the factor `f`**), off with `valley_confined=False`, and not yet available
  with `backwater`.
- Backwater hydraulics, as an option: `fluvtree.hydraulics.GraduallyVariedFlow`,
  the steady gradually varied water-surface profile by the standard step method.
  `FiniteVolumeSolver(hydraulics=...)` solves the flow depths together with the
  bed in each step, and writes the segment fields `h` and `water_surface`.
  `GravelBed`, `SandBed`, and `DiffusionProcess` take `backwater=True` and
  `water_level` (a water-surface elevation at base level, or `"normal"`). The
  water surface at base level is the network's: the outlet-node field
  `water_surface_bl`, set by `RiverNetwork.set_water_surface_bl(elevation)` or
  `RiverNetwork.set_normal_flow_bl()` and read at every solve; `water_level`
  writes it. It has no default: a backwater with neither is refused. Sediment leaves each cell at the transport capacity of its own
  section. Subcritical flow only.
- Step-size control in `FiniteVolumeSolver.evolve` (`step_control=True`, the
  default): each `dt` may be covered in several shorter steps. With backwater,
  one trial linear solve per step shows how many grid cells the place where the
  channel meets its valley walls would cross, and the step is shortened so that
  it crosses about one; a step that does not converge is retaken at half its
  length; a step grows by at most 10 % over the one before it. The wall-bound
  transition is spread over its grid cell (`fluvtree.width.mean_excess`, an
  arithmetic cell mean of the channel width).
- Closure interface for varied flow: `friction_slope_fixed_width(Q, h, b)` and
  `friction_slope_self_formed(h)`, the inverses of `flow_depth_fixed_width` and
  `channel_depth`, on `GravelClosure` and `SandClosure`.
- `FiniteVolumeSolver` (`fluvtree.solvers.finite_volume`): the Exner balance in
  conservative (flux) form, beside `DiffusionSolver`. Each node is a cell, and
  each face between cells carries one sediment flux from the closure, so the
  solver takes any closure and any mix of self-formed and wall-bound faces. A
  damped Newton iteration drives the sediment imbalance of every cell to `tol`;
  the flux derivative is taken numerically from the closure's own flux, and the
  assembly is vectorized. Time integration is BDF2 on the stored volume, as in
  `DiffusionSolver`. After each `evolve`, the solver writes the segment fields
  `b` (channel width) and `wall_bound` to the network. No sediment moves up an
  adverse bed slope, and a face with no water (`Q = 0`) carries no sediment.
  Diagnostics: `face_state`, `boundary_fluxes`, and `stored_volume`.
- `b_engineered`: an optional segment field that imposes a channel width from
  outside (`nan` wherever none is imposed). It takes precedence over the width
  that the closure proposes. An imposed width that exceeds the valley width
  raises a `ValueError`.
- `fluvtree.width.select_channel_width`: the one place where a channel width is
  chosen. The closure proposes the width that it would form on its own; this
  function selects `b` from that proposal, the valley width `B`, and any imposed
  width, and flags where the flow is wall-bound. A closure never reads `B` and
  never limits a width.
- `LongProfileSolver` (`fluvtree.solvers.base`): the shared base of the two
  long-profile solvers.
- Fixed-width transport on the closure interface:
  `TransportClosure.sediment_discharge_fixed_width(Q, S, b)` and
  `flow_depth_fixed_width(Q, S, b)`, plus the marker `self_formed` (`False` for
  a closure with no self-forming theory).
  - `GravelClosure.sediment_discharge_fixed_width`: Wickert and Schildgen
    (2019), Sect. 2.2. The coefficient is `0.17**(3/5)`, not the 0.345 printed
    in the paper (the same number rounded), so that the flux equals the
    threshold-width flux exactly at the threshold width. No transport at or
    below the threshold. Also `shields_stress_fixed_width`.
  - `SandClosure.sediment_discharge_fixed_width`: Engelund–Hansen on the
    Manning depth, `Q_s = k_w Q**1.7 b**-0.7 S**1.65`, with the coefficient
    `k_Qs_fixed_width`. It equals the self-formed flux at the self-formed
    width.
- `UnconfinedValleyWarning` (`fluvtree.processes.alluvial`).
- Design and enhancement notes: `docs/DESIGN-general-width.md`,
  `docs/ENHANCEMENT-hydraulic-radius.md`,
  `docs/ENHANCEMENT-lakes-and-fine-sediment.md`, and
  `docs/NOTE-bankfull-stage-and-intermittency.md`.
- `README.md`: an introduction, a first run, and sections on channel width
  against valley width and on the two solvers. This changelog.

[Unreleased]: https://github.com/MNiMORPH/FluvTree/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/MNiMORPH/FluvTree/tree/v0.1.0
