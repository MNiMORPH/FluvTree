# Lakes under normal flow: the Lake class

**COMPLETE** (2026-12-09; proposals adopted by AW the same day)

Branch `feature/lake` (worktree `~/models/FluvTree-lake`), from `main` at 90c5dec.
Design approved by AW (2026-12-09, "Yes"): a lake under standard normal-flow GRLP,
deltas built by a sudden normal-flow-to-no-velocity transition. "Standard GRLP" is
the self-formed gravel channel capped at the valley width (GravelBed,
`valley_confined=True`), AW 2026-12-09: "GRLP's channel will be at its maximum at
valley width: yes."

## Bit-identity references (before any change)

`docs/analysis-lake/bit_identity.py` hashes the bed after five 5-yr steps of the
five-river network (base level 0 m) under six set-ups; `bit_identity.json` holds
the hashes taken at 90c5dec; `--check` compares.

```
confined 9c7c01f81dc4a09e0311eeb36c90ad6975fd8928d6df0d5ccf678485da890fd9
unconfined_diffusion dcde076a1a22f76c3aea4be5d744f6d174353ce99fa99207cbf5eb877e170d63
unconfined_rh 9c7c01f81dc4a09e0311eeb36c90ad6975fd8928d6df0d5ccf678485da890fd9
confined_backwater c21f25dfb6eb17494a9de63d7de86c2919d0781f1385cf9ae3a570ba2af5d93c
confined_selfformed 05f62afde21c4d88f700a930c99b4702207ed10e5b7882e940b58ce7134b6ec6
unconfined_selfformed dcde076a1a22f76c3aea4be5d744f6d174353ce99fa99207cbf5eb877e170d63
```

(confined = unconfined_rh because the example imposes a 50 m channel,
`b_engineered`; the self-formed cases remove it.)

After the implementation (7246bc7) `--check` prints
`bit-identical: {'confined': True, 'unconfined_diffusion': True, 'unconfined_rh': True, 'confined_backwater': True, 'confined_selfformed': True, 'unconfined_selfformed': True}`.

## Decisions

- **API.** `network.add_lake(outlet=(segment, node_index))` returns a
  `fluvtree.lake.Lake`, kept in the graph attribute `lakes`
  (`network.lakes`, `network.remove_lake`). The solver reads it before every
  step, as it reads `z_bl`. `fluvtree.Lake` exported.
- **Solver.** The rule lives in `FiniteVolumeSolver._slopes` (normal flow).
  GravelBed `valley_confined=True` already uses it. `valley_confined=False`
  with a lake on the network at bind time takes
  `FiniteVolumeSolver(valley_confined=False)` (as the hydraulic-radius work did),
  tol 1e-6, no niter or gravel_attrition; a lake seen at a step by a process
  bound to the DiffusionSolver raises. Refused: backwater, rock (`z_floor`),
  width_mode.
- **Extent per step, level per iterate.** The extent (which faces the rule
  acts on) is found from the bed at the start of each (sub)step; the level
  `L = z[outlet]` is taken at every Newton iterate, so a sill cut in the step
  lowers the lake in the same step, and the Jacobian carries the outlet's
  column. The extent includes nodes below `L + lake_band`: above that the
  rounded max is exactly `z_down`, so a node entering or leaving the extent
  changes neither the slope nor its derivative; only connectivity is held
  over the step.
- **Field.** Segment field `lake_level`: L where the bed is below it, nan
  elsewhere (written after every evolve when the network has a lake).

## Proposals for AW

**Adopted (AW, 2026-12-09):** "use them": the band and the lake level at the outlet node's bed stand as the
lake rule for GRLP and SRLP. They may later be superseded by gradually varied flow, but AW finds them "very
effective and very useful" for combining GRLP or SRLP with lakes, possibly in the long run.

- `lake_band = 0.01 m` (`FiniteVolumeSolver.lake_band`), the band over which
  max(z_down, L) is rounded by the quadratic of `_positive_part`.
- `L` = bed of the outlet node (alternative: plus the critical depth over the
  sill; not built).
- In the example, the 50 m channel imposed by five_rivers_lake.py
  (`b_engineered`) is removed so the channel is GRLP's self-formed one capped
  at the 1 km valley; supplies kept at five_rivers_lake.py's absolute values.

## Tests and bites (tests/test_lake.py, 8 tests, 0.6 s)

Each sabotage applied to committed source, the file run, the source restored:

| sabotage | fails |
|---|---|
| inflow into lake cells deleted (non-flux form) | conserves, delta, confluence, jacobian |
| lake rule removed from `_slopes` | conserves, delta, level-follows, confluence, jacobian |
| L frozen at the step's start | conserves, level-follows, jacobian |
| extent walk follows one tributary only | confluence |
| Jacobian without the outlet column | jacobian |
| unconfined lake not routed to the FV solver | unconfined |
| `lake_band = 1.0` (reaches nodes above the sill) | empty-lake bit-identity |

Dead end: widening the extent criterion to `L + 1 m` did not bite the
empty-lake test, by design: above `L + band` the rounded max is `z_down`.

Default tier (`tests/run_tests.py -j 3`):
`every file (tier default): 1301 passed, 0 failed, 4 skipped or expected to fail, in 159 s (99 files, 104 jobs, 3 workers)`

## Example: examples/five_rivers/five_rivers_lake_grlp.py (8.5 s)

```
equilibrium without the lake: 4000 yr; largest bed change on the last step 1.1e-05 m/yr
sill on river 3 at 18.0 km (node 32), crest 31.99 m (gravel)
 0.0 yr: lake nodes 14; level 31.99 m; sill 31.99 m; largest change below the sill on river 3 +0.00 m, on river 5 +0.00 m
 1.0 yr: lake nodes 13; level 30.71 m; sill 30.71 m; largest change below the sill on river 3 -0.94 m, on river 5 -0.09 m
 2.5 yr: lake nodes 11; level 29.83 m; sill 29.83 m; largest change below the sill on river 3 -1.69 m, on river 5 -0.35 m
 5.0 yr: lake nodes  7; level 28.91 m; sill 28.91 m; largest change below the sill on river 3 -2.53 m, on river 5 -0.73 m
 7.5 yr: lake nodes  4; level 28.26 m; sill 28.26 m; largest change below the sill on river 3 -3.14 m, on river 5 -1.04 m
10.0 yr: lake nodes  0; level nan m; sill 27.87 m; largest change below the sill on river 3 -3.59 m, on river 5 -1.30 m
15.0 yr: lake nodes  0; level nan m; sill 27.75 m; largest change below the sill on river 3 -3.85 m, on river 5 -1.72 m
lake gone at 8.8 yr
```

## Later work

- A water budget (closed basins, evaporation); a Lake with rock under the
  alluvium; a Lake with width_mode (DiffusionSolver).
