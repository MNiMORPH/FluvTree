# Enhancement (draft): hydraulic radius in place of flow depth in the shear stress

Status: **step 1 built for normal flow** (branch `feature/hydraulic-radius`, 2026-11-26; AW: "switch over to
hydraulic radius" for the finite-volume solver). Open: the hydraulic radius under backwater, the rule below the
discharge floor, and sidewall friction (Sect. "As built" below). Written first as a parked enhancement.
Related: GRLP issue #20 and `docs/hydraulic_radius_correction.md` in the GRLP repository (the self-formed channel);
FluvTree issue #1 (the sand-bed singularity at `S -> 0`); `DESIGN-general-width.md` (the finite-volume solver).

## The decision

The closures compute the boundary shear stress from the flow depth, `tau = rho g h S`: the wide-channel
approximation, in which the hydraulic radius `R_h = A / P` equals the depth. Should they use `R_h`?

## Two cases, which differ

**The self-formed channel (`DiffusionSolver`, GRLP and SRLP).** This case is already worked out in the GRLP note
cited above. In short, from that note: the length that the threshold closure fixes is the hydraulic radius; the
width that follows from continuity is then the wetted perimeter and not the bed width; and the sediment discharge
is corrected by one linear cofactor, `f = b_true / b_wide = R_h / h_true`, re-evaluated inside the iteration. The
power law and its analytical solutions keep their form (`f` is close to 1 for rivers of substantial size), and the
correction brings a competence-limited self-arrest at a discharge floor `Q_min = 8 u R_h**2`, where the channel
reaches `b / h = 2`. So for the self-formed channel the hydraulic radius does not cost the analytical elegance; it
adds a cofactor and a limit.

This bears on a property seen while building the finite-volume solver: a self-formed gravel-bed river with no
sediment supply narrows and keeps moving gravel, flattening towards zero slope. That follows from the bank-full
assumption (`NOTE-bankfull-stage-and-intermittency.md`). With the cofactor it would stop at the competence limit
instead.

**The fixed-width channel (`FiniteVolumeSolver`: wall-bound or engineered).** Here the width is given, and the
depth follows from the resistance relation. With the hydraulic radius, `R_h = b h / (b + 2 h)` enters both the
resistance relation and the shear stress, and the depth no longer has a closed form: it is the root of one equation
per face. That suits the finite-volume solver, which already takes any flux function and differentiates it
numerically. Nothing in the solver changes; each closure's fixed-width rate solves for its own depth.

## What it would take

1. Self-formed: port the cofactor from the GRLP note into `GravelClosure` and `SandClosure` (and so into
   `DiffusionSolver`, which must carry `f` in its iteration). Decide whether it is on by default; the GRLP and SRLP
   bit-for-bit comparisons need it off, or GRLP needs it too.
2. Fixed width: in each closure's `flow_depth_fixed_width`, solve the resistance relation with `R_h` (a
   one-dimensional root, vectorized; the wide-channel depth is the first guess), and use `rho g R_h S` in the
   transport law.
3. Keep the identity that joins the two: at the self-formed width, the fixed-width rate equals the self-formed
   rate. With the hydraulic radius on both sides it must still hold exactly; with it on one side only, the flux
   steps where a channel meets its valley walls. So the two parts go in together.
4. Bank friction. A rectangular channel with rough walls is not the same as one with smooth walls, and valley walls
   are not channel banks. A wall-bound flow may want a sidewall correction (bed and wall stresses partitioned)
   rather than the plain hydraulic radius. The GRLP note makes the matching caveat for the self-formed channel: the
   closure's premise gives out near `b / h = 2`.

## As built (2026-11-26)

- `GravelClosure(..., hydraulic_radius=True)` and `SandClosure(..., hydraulic_radius=True)`; `False` by default and
  unchanged to the last bit. The closure supplies two hooks, the coefficient of its resistance law
  `u = K S**0.5 R_h**(2/3)` and its transport rate per unit width at a given `R_h` and slope; the algebra of the
  rectangular section is shared (`closures/base.py`).
- Fixed width: the depth is solved from continuity (Newton, from the wide-channel depth); the stress is
  `rho g R_h S`.
- Self-formed: the banks hold `R_h` at `channel_depth(S)`; the bed width is the note's closed form; the load is the
  wide-channel load times `f`. Checked: `f = b / b_wide = R* / h` to 1e-12 (0.988525 for gravel at Q = 100 m3/s,
  S = 0.005, D = 0.03 m; 0.995954 for the sand test river), and the fixed-width law meets it at the self-formed width.
- Below the discharge floor `Q_min = 8 u R***2` the width is **held at the floor's own, 4 R\***. This is provisional
  and mine: properly the width there is inherited from the channel's history, which is step 2 (a tracked channel).
  With it the load is continuous across the floor (half the wide-channel load there), and a gravel bed stops moving
  once `R_h` falls below `R* / (1 + epsilon)`.
- Processes: `GravelBed` and `SandBed` take `hydraulic_radius`; the default is `True` for a river confined by its
  valley under normal flow, `False` with `valley_confined=False`, and `False` for now with `backwater`.
- **Update, 2026-11-26:** the hydraulic radius under backwater is available with a channel of given width and a
  floodplain (`backwater=True, floodplain=True`; `DESIGN-thalweg-and-floodplain.md`, Sect. 6). The item below stands
  for the single self-formed channel.
- **Not built: the hydraulic radius under backwater.** A self-formed section at a given depth needs its width and
  friction slope solved together, and below the floor the answer depends on the rule above; with the provisional rule
  the section relation is not single-valued. Asking for both raises `NotImplementedError`. This is the case AW wants
  it for (a channel in deep standing water), so it is the next piece, together with the tracked channel bed.
- **Update, 2026-12-10: built** for the single self-formed channel (`backwater=True, hydraulic_radius=True`, no
  floodplain), on branch `feature/backwater-hydraulic-radius`. The section at a depth is found in closed form on the
  branch above the floor (`TransportClosure.self_formed_at_depth`); a section deeper than the floor channel keeps its
  width. Below the floor slope the backwater section and normal flow then differ (the floor rule above is not that
  of the backwater). Proposals and measurements: `docs/analysis-backwater-hydraulic-radius/NOTES.md`.
- The examples in `examples/gravel_confined/` pass `hydraulic_radius=False`, so that they show the effect of the
  valley walls alone and their figures and numbers stand.

## Open questions

- Is the correction worth carrying for the rivers FluvTree is used on? The GRLP note finds it negligible for
  substantial rivers and material only for small, steep or coarse reaches. A valley-wall-bound flood, deep relative
  to its width, is a case in which it may matter more; that has not been sized.
- On by default, or a closure option?
- Under backwater (project 2 of `DESIGN-general-width.md`) the depth comes from the varied-flow calculation, which
  needs the same resistance relation. Writing the resistance once, as a friction closure, is where the hydraulic
  radius would then live.
