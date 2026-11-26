# FluvTree engine architecture — canonical state + processes

Status: **design settled (option A); to be built.**
Author: Andy Wickert + Claude Code. Date: 2026-07-29.

## Guiding principle

> **FluvTree holds what is. Its methods modify what is.**

The network's state is a single canonical object — a directed convergent graph.
Every physical model (GRLP, TerraPIN, stream-power incision, a user rule) is a
**process**: a method that reads named fields off the graph, computes, and writes
named fields back. No process owns state; the graph owns state, and processes
operate on it. This is what makes an *arbitrary* ruleset possible — adding a new
process is writing one class, not wiring new pairwise sync between models.

## The topology is fixed

Topology does not change through time (no capture, avulsion, or divide migration).
This is the enabling assumption: every process's mapping from graph structure to
its own working indices is built **once** and stays valid for the whole run. GRLP's
global sparse-matrix index map, TerraPIN's one-cross-section-per-node array — all
of it can be cached. Nothing renumbers.

## Canonical state: what lives where

The graph is a `networkx.DiGraph`, edges point downstream.

- **Edges are segments (reaches).** Each carries the along-reach interior arrays:
  `x, y, z, Q`, and whatever a process needs (`B`, sediment, grain size, …). These
  are the *interior* nodes of the reach; the reach's two endpoints live on the
  graph nodes it connects.
- **Nodes are junctions** (channel heads, confluences, the outlet). Each carries
  the scalar state at that point: `x, y, z, Q, s`, and the boundary role
  (source / confluence / outlet).

**Reach-assembly convention — and its limits.** A full profile over a reach can be
assembled as `hstack(upstream node, edge interior array, downstream node)` — the
pattern `setupDomain.py` uses — with endpoint values held once on the shared node.
This shared-junction-node interpretation is natural for a process with **one degree
of freedom per node** (e.g. TerraPIN, one cross-section per node).

But it is a **per-process interpretation, not a universal convention** — and in
particular it is *not* how GRLP discretizes. Verified against
`grlp@366fb3e` (`Network.compute_Q_s`, `solver._face_conductance`): **GRLP has no
shared junction degree of freedom.** Each segment owns *all* its nodes; a confluence
node is the downstream segment's own first node (`z_down = downseg.z[0]`), and the
tributaries contribute their distinct last nodes — the coupling is a special row in
GRLP's matrix, not a shared variable. So the GRLP process carries the **full**
segment array on each edge and treats junction nodes as topological markers only.

The substrate therefore stores whatever fields a process needs and stays agnostic:
full-array-on-edge (GRLP) and shared-node-endpoints (per-node processes) both live
on the same graph. Where two processes must agree at a junction, that agreement is
arranged explicitly by the schedule and the fields they share — not assumed from a
single canonical junction `z`.

## The process interface

A process is an operator over the graph:

```python
class Process:
    reads  = (...)   # named fields it consumes   (for scheduling / validation)
    writes = (...)   # named fields it produces
    def step(self, G, dt):
        ...          # read G's fields, compute, write G's fields back
```

Processes may hold **parameters and cached index maps** (fixed topology makes the
cache safe), but never the canonical physical state — that is always read fresh
from `G` and written back to `G`.

## The scheduler

An ordered list of processes, run each `dt`. This is the generalization of the
hand-written GRLP↔TerraPIN loop in `terrapin-grlp-coupling.md` — that loop *is* a
two-process schedule; here the sequence is data, not code:

```python
for _ in range(nt):
    for proc in ruleset:      # ordered list of Process objects
        proc.step(G, dt)
    t += dt
```

Order matters and is the modeler's to set (lateral before vertical, etc.). Because
processes declare `reads`/`writes`, the scheduler can later validate an ordering or
warn on a read-before-write — not needed for v1, but the declaration earns its place.

## The three doors, as processes

The earlier "three doors" were never three variants of one solver; under (A) they
are three peer processes on the shared graph:

| Door | Process | Numerics | Reuses |
|---|---|---|---|
| 1 — transport-law variants | GRLP-family | GRLP's **implicit** tridiagonal solve, `_face_conductance` swapped | GRLP matrix machinery + graph |
| 2 — arbitrary user rule | `ExplicitRule` | forward-integrate a supplied `dz/dt` | graph substrate only (CFL-bound) |
| 3 — stream-power incision | `StreamPower` | its **own** explicit/upwind scheme | graph substrate only |
| (lateral) | TerraPIN | event-driven per-node cross-section | graph substrate + `terrapin` |

The trap to avoid: do **not** force door 3 into GRLP's diffusion solver. Each
process owns its own numerics; the engine only owns the graph and the schedule.
GRLP's implicit large-`dt` stability is a property of the GRLP process, not of the
engine, and it survives only for the diffusion family (door 1).

**Three tiers, not two.** The extraction seam is not a clean "topology = generic,
everything else = GRLP." There is a middle tier: some of the *river machinery* —
the implicit tridiagonal assembly, the confluence junction cell, the Picard/BDF2
time integration, the ghost/boundary handling — is reusable by **any
transport-limited rule**, not just gravel. Only the flux law itself
(`_face_conductance` + `C0`, the `k_Qs · Q · S^{7/6}` closure) is GRLP-specific.
So the layering is: (1) **generic substrate** — topology + traversal + state,
no physics; (2) **transport-limited engine** — the implicit machinery, parameterized
by a supplied flux closure; (3) **GRLP closure** — the gravel flux law that plugs
into tier 2. Door-1 rules reuse tier 2 with a different closure; doors 2–3 sit only
on tier 1. Tier 2 is worth factoring out of GRLP eventually, but tier 1 is the
first and cleanest extraction.

### Tiers 2 and 3 as built: two long-profile solvers and the width selection

*Added 2026-11-26 (branch `feature/general-width`). The paragraph above is the
design as it stood on 2026-07-29; this section states what the code now does.
Design: `DESIGN-general-width.md`.*

Tier 2 lives in `fluvtree.solvers` as **two long-profile solvers on one base**.

- **`LongProfileSolver`** (`solvers/base.py`) holds what the two share and no
  discretization: access to the network's per-segment `x, z, Q, B`; the global
  node ordering and the topology, built once; the boundaries (`S0` per channel
  head or a network-level `Q_s_0`, and `z_bl`/`x_bl` at the outlet); the
  valley-storage geometry (`fluvtree.valley`), through which both solvers
  conserve stored sediment volume; the two-level BDF2 history; and the warning
  where a segment with `Q = 0` joins one that carries water.
- **`DiffusionSolver`** (`solvers/diffusion.py`) is the finite-difference
  solution of the Exner equation with the power law `Q_s = k_Qs I Q S**p`
  substituted and expanded – the implicit machinery described above, with Picard
  iteration. It reads `p`, `conductance_exponent`, `k_Qs`, and `lambda_p` off the
  closure, and it reproduces GRLP and SRLP. It takes the self-formed channel
  everywhere.
- **`FiniteVolumeSolver`** (`solvers/finite_volume.py`) is the same sediment
  balance in conservative (flux) form. Each node is a cell; each face between
  neighboring cells carries one sediment flux, which the closure supplies; a
  cell changes by what crosses its faces. The residual of a cell is its sediment
  imbalance over the step, and a damped Newton iteration drives it to zero. Each
  face flux is linearized by its tangent, and the solver takes the slope
  derivative numerically from the closure's own flux. The face index arrays are
  built once, and the assembly is vectorized. Because the flux law stays
  explicit, this solver takes any closure and any mix of self-formed and
  wall-bound faces. It writes the segment fields `b` (channel width) and
  `wall_bound` to the graph, and it reads the optional segment field
  `b_engineered` (an imposed channel width; `nan` where none).

**The closure interface (tier 3)** therefore has two parts. A
`TransportClosure` supplies (1) the power law that `DiffusionSolver` expands –
`k_Qs`, `p`, `conductance_exponent`, `sediment_discharge(Q, S)` – and (2) the
answers to the two questions that `FiniteVolumeSolver` asks: what is the rate
at a given channel width, `sediment_discharge_fixed_width(Q, S, b)`, and what
width would the river form on its own, `channel_width(Q, S)`? A closure with no
self-forming theory sets `self_formed = False`. At `b = channel_width(Q, S)` the
fixed-width rate must equal the power-law rate. `GravelClosure` and
`SandClosure` implement both parts.

**The width selection sits between the solver and the closure**, in
`fluvtree.width`, and holds no physics. In order: (1) an imposed channel width,
where one is given; (2) otherwise the width that the closure proposes, limited
to the valley width `B`; (3) otherwise `B`. It also flags where the channel has
reached its valley walls. The closure never reads `B` and never limits a width.

**The process chooses the solver.** `DiffusionProcess` (and its presets
`GravelBed` and `SandBed`) takes `valley_confined`, `True` by default, and binds
`FiniteVolumeSolver`. With `valley_confined=False` it binds `DiffusionSolver`
and issues `UnconfinedValleyWarning`.

`DiffusionSolver` takes normal flow. `FiniteVolumeSolver` takes normal flow by
default, and with `hydraulics=GraduallyVariedFlow(...)` (`fluvtree.hydraulics`) it
solves the gradually varied water-surface profile together with the bed: the flow
depths become unknowns beside the bed elevations, and the closure supplies the
flow resistance (`friction_slope_fixed_width`, `friction_slope_self_formed`).
Added 2026-11-26 on the branch `feature/backwater`; `DESIGN-general-width.md`,
Sect. 5a.

## GRLP as a process under (A)

`grlp.Network` becomes an **adapter**, not a state owner:

1. On construction, read topology from `G`, build the global index map **once**.
2. Each `step(G, dt)`: borrow `z, Q, B` arrays from `G`'s edges/nodes, assemble and
   Picard-solve exactly as today (`solver.evolve` for one step), write `z` back to
   `G`.

GRLP's numerics are untouched. What changes is ownership: `z` no longer lives on
`Segment`; it lives on the graph and is borrowed for the solve. The fixed-topology
guarantee is what lets the index map be cached across steps.

## Sediment double-counting (carried over from the TerraPIN note)

Still holds and is now a scheduling property: GRLP's vertical `dz` already carries
the vertical sediment budget; TerraPIN's *lateral* `sediment_out` is the only new
contribution feeding GRLP's `ssd`. Read `sediment_out` after a **lateral** op,
discard it after the vertical `sweep`. See `terrapin-grlp-coupling.md`.

## Extraction & provenance

The generic substrate (tier 1) is **extracted, not grafted.** GRLP's network code
never lived in its own file — `Network` is a class inside a single large
`grlp/grlp.py`, its commits interleaved with physics — so a faithful per-file
history transplant is not available, and `git filter-repo` would only import the
whole file's history (physics and all) as noise. Therefore:

- **GRLP stays the living record** of that code's evolution; its history remains in
  GRLP where the file lives.
- **FluvTree gets a fresh extraction commit** with explicit provenance: extracted
  from `grlp@366fb3e` (v2.1.0). Record the source SHA in the commit and here.
- Hard-won rationale (why the junction cell uses the flux coefficient not the
  Jacobian; why de-pad) is carried as **code comments**, not as a git graft.

### Dependency direction — the guardrail

GRLP is published (RTD, PyPI, Zenodo DOIs). FluvTree is early. **Published GRLP must
not depend on prototype FluvTree** — that would chain a stable, citable release to a
moving target. So:

- The substrate's **home is FluvTree**; GRLP-standalone keeps its own `Network`
  as-is and shipped.
- The **GRLP process inside FluvTree is a thin adapter** that reuses GRLP's solver
  numerics on FluvTree's substrate.
- Re-homing GRLP-standalone onto the shared substrate is a **future** option, gated
  on FluvTree stabilizing — not a now-decision. One implementation is the goal;
  not coupling the library to the prototype is the constraint on getting there.

### Benchmark back to stable GRLP

The GRLP adapter must reproduce standalone GRLP. **Stable GRLP here (`grlp@366fb3e`,
v2.1.0) is ground truth:** evolve the same network from identical initial conditions
with both, and assert the elevation profiles match to tolerance. This is the
regression that lets the adapter refactor proceed safely.

## Open items

- **State schema.** Pin the exact field names and where each lives (edge vs node),
  and the reach-assembly convention, as a small written contract all processes obey.
- **GRLP adapter.** The focused refactor: `Network` reads/writes graph state instead
  of owning it. Numerics unchanged; ownership moved.
- **Scheduler v1.** Ordered list + `step(G, dt)`; `reads`/`writes` declared but
  validation deferred.
- **Units reconciliation** (TerraPIN areas ↔ GRLP `ssd`) — still open from the
  coupling note.
- **Whose `x,y`?** Node coordinates duplicated onto edge endpoints in
  `setupDomain.py`; under (A) they are canonical on the node — confirm no process
  needs a private copy.
