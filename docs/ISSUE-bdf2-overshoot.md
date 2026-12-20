# Issue (draft): BDF2 carries the bed past a limit that the fluxes respect

Status: **both cases handled, 2026-12-20** (see the update at the end; the scheme itself is still BDF2). Before:
open; project 4 of `DESIGN-general-width.md` (AW, 2026-11-26: write a note, and raise it as a GitHub
issue when it is met on `main`). It is met on the branch `feature/general-width` already (below).

## What happens

The long-profile solvers step in time with second-order BDF2,

    a V(n+1) - b V(n) + c V(n-1) = dt * (flux in - flux out + source) ,

so the new stored volume is set by the fluxes *and* by the trend of the last two steps. Where the fluxes shut off
– the bed reaches a non-erodible floor, a transport threshold, or base level – the trend term does not: the bed
keeps moving for a step or more with nothing carrying the sediment away. The scheme is second-order accurate but
not bound-preserving. The step still conserves sediment in the BDF2 sense; what is lost is the physical bound.

## Where it has been seen

1. **At a bedrock floor** (frozen branch `feature/valley-wall-width`, reported in its handoff): a converged step
   left the bed 0.30 m below bedrock, and a research run ended 0.59 m below it. The research runner works around it
   by retaking such steps as backward Euler.
2. **With growing time steps and no sediment supply** (this branch, `FiniteVolumeSolver`, found while writing
   `examples/gravel_confined/`, reproduced 2026-11-26). A 100-km gravel reach (Q = 100 m3/s, D = 0.03 m, 1-km
   nodes, base level 0 m) starting at twice the threshold slope `S_c`, with `dt = 10 yr * growth**k`:

   | channel | dt growth per step | final S / S_c | lowest bed [m] |
   |---|---|---|---|
   | engineered, b = 60 m | 1.3 | 0.999610 to 0.999975 | 2.4102 |
   | engineered, b = 60 m | 1.1 | 1.000000 to 1.000000 | 2.4111 |
   | self-formed | 1.3 | -0.019755 to -0.000566 | -3.2386 |
   | self-formed | 1.1 | 0.000000 to 0.000000 | 0.0000 |

   With a growth factor of 1.3 the engineered channel ends below its threshold slope, and the self-formed channel
   ends with adverse slopes and its bed 3.24 m below base level. No warning is issued. Constant steps and a growth
   factor of 1.1 stay within the bounds. The variable-step BDF2 weights grow with the step ratio, which is the
   likely reason that fast growth is worse (not yet shown).

Reproduction (from the repository root, with `src` on the path):

```python
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.closures.gravel import GravelClosure

YR, Q, D, b = 3.15576e7, 100.0, 0.03, 60.0
g = GravelClosure(D=D)
S_c = (g.tau_star_c * g.R * g.g ** 0.3 * D ** 0.9 * b ** 0.6 / (0.17 ** 0.6 * Q ** 0.6)) ** (10 / 7.0)
x = np.arange(0.0, 100e3 + 1.0, 1e3)
x_bl = x[-1] + 1e3
for engineered in (True, False):
    for growth, n in ((1.3, 60), (1.1, 150)):
        rn = build_network([[]], [[]], x=[x.copy()], z=[2 * S_c * (x_bl - x)], Q=[np.full(x.size, Q)],
                           B=[np.full(x.size, 500.0)], S0=2 * S_c, x_bl=x_bl, z_bl=0.0, Q_s_0=0.0)
        if engineered:
            rn.set_segment_field(0, "b_engineered", np.full(x.size, b))
        solver = FiniteVolumeSolver(rn, g)
        for k in range(n):
            solver.evolve(nt=1, dt=10 * YR * growth ** k)
        S = solver.face_state()["S"]
        print(engineered, growth, S.min() / S_c, S.max() / S_c, rn.get_segment_field(0, "z").min())
```

**Update, 2026-11-26 (branch `feature/backwater`).** `FiniteVolumeSolver.evolve` now limits the growth of a step to
10 % over the one before it (step-size control, `DESIGN-general-width.md`, Sect. 5a). With it, the four cases of the
table above all end within their bounds (S / S_c of 1.000000 engineered and 0.000000 self-formed, lowest bed 2.4111 m
and 0.0000 m, for requested growth of both 1.3 and 1.1). This is a guard on the symptom: the trend term is still not
bound-preserving, and the floor case (1) is not addressed.

## Directions (none chosen)

- Backward Euler where a cell is at or near a bound, BDF2 elsewhere. Simple; first-order there; needs a rule for
  "near".
- Limit the history term so that the extrapolated trend cannot carry a cell past the bound (a limiter, as in
  bound-preserving schemes for conservation laws).
- A different second-order implicit scheme with better monotonicity (for example TR-BDF2, or an L-stable
  two-stage Runge–Kutta scheme), at twice the cost per step.
- Bound the step-size ratio as a guard (cheap; does not address the floor case).

Whatever is chosen must keep exact conservation, and second-order accuracy away from the bounds, and should be shown
on the two cases above and on the frozen branch's floor case.

**Update, 2026-12-20.** Both cases are handled, by the first direction above and by the guard:

1. At a bedrock floor: a node that a BDF2 iterate leaves below a tapered floor is stepped as backward Euler in that
   step, node by node (`DiffusionSolver`, and the `FiniteVolumeSolver` through `engine.euler_where_below`); the step
   conserves with its own per-node weights (`step_weights`). Tests: `tests/test_bdf2_floor_bound.py`,
   `tests/test_hanging_junction.py`. On the hanging-junction case of the frozen branch's handoff (60 steps of
   10 yr) the lowest bed is 0.0006 m below the floor under the default iteration and 0.0000 m under Newton.
2. Growing steps with no supply: rerun on `feature/backwater-consolidated`, the four cases of the table end at
   S / S_c of 1.000000 (engineered, lowest bed 2.4111 m) and 0.000000 (self-formed, lowest bed 0.0000 m), by the
   step-size control. With `step_control=False` the trend term can still carry the bed past these bounds.

The sediment budget of a run under BDF2 is in `docs/analysis-bdf2-run-budget/NOTES.md`.
