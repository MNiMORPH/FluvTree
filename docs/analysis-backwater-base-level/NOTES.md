STATUS: IN PROGRESS

# Base level in time together with backwater (`base_level` with `hydraulics`)

Branch `feature/backwater-base-level`, worktree `~/models/FluvTree-backwater-base-level`,
from `main` at b1d4be3. Python: `/home/awickert/anaconda3/bin/python`, `PYTHONPATH=src`,
`OMP_NUM_THREADS=1`.

## 1. Why the combination was refused

Read from the code at b1d4be3 (`src/fluvtree/solvers/finite_volume.py`,
`src/fluvtree/hydraulics.py`); nothing here is from memory.

**What `base_level` changes each step.** `evolve(base_level=f)` sets, in `take(sub)`,
`self.z_bl = float(f(t + sub))`: the bed elevation at base level at the step's end, on
the solver. It is written to the network (`network.set_z_bl`) once, after the last step
of the call. It moves nothing else: not `x_bl` (a move in `x` is read from the network
by `_read_base_level` at the start of a call, and restarts BDF2), and not the water
surface at base level.

**What the hydraulics' downstream boundary reads.** `GraduallyVariedFlow._outlet_boundary`
reads two things at every evaluation of the step equations:

1. `s.z_bl`, the solver's attribute (through `_flow_bed_at_base_level`; the
   `CompoundChannelFlow` takes its bank height off it). So a `z_bl` moved by
   `base_level` already reaches the flow within the step.
2. `self.water_level`, a property that reads the network's node field
   `water_surface_bl` of the outlet node: an **absolute elevation** [m], or the
   string `"normal"`. With an elevation, the depth at base level is
   `water_level - z_bl`, and the boundary refuses (`ValueError`) where that is
   not positive.

**So the refusal was a missing decision, not a missing mechanism.** With
`water_level="normal"` the combination works with the `raise` taken out and nothing
else: the outlet row is `S_f L = z_out - z_bl`, and `z_bl` is the moved one. With an
elevation, nothing moves the water surface when the bed at base level moves, so a
falling base level would only deepen the water over a hole at the outlet (the river
above feels the water surface, not the bed under it), and a rising one would lift the
bed through the water surface and stop the run. What the water surface does when base
level moves had not been decided.

## Sources read (so a restart can skip them)

- `src/fluvtree/solvers/finite_volume.py` (whole file)
- `src/fluvtree/hydraulics.py` lines 120-450 (`GraduallyVariedFlow`), 585-671
  (`CompoundChannelFlow` outlet)
- `src/fluvtree/solvers/base.py` (`_read_base_level`, `_restart_where_changed`)
- `src/fluvtree/solvers/engine.py` (`march`, `euler_where_below`): not changed
- `src/fluvtree/processes/alluvial.py` (`DiffusionProcess` arguments and `step`)
- `src/fluvtree/network.py` (`set_z_bl`, `set_water_surface_bl`, `set_normal_flow_bl`)
- `tests/test_backwater.py`, `tests/test_rock_backwater.py`, `tests/test_forcing_order.py`
