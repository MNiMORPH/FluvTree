"""
Solvers: the numerical engines, named by their mathematical form.

- ``diffusion`` -- power-law nonlinear diffusion (transport-limited long profile);
  the implicit ``DiffusionSolver`` on the shared network, parameterized by a
  transport closure.
- ``finite_volume`` -- the Exner balance in conservative (flux) form, for any
  closure and for channels confined by their valley: ``FiniteVolumeSolver``. It is
  named for its method: what sets it apart from ``diffusion`` is not the equation
  but that the flux law is kept explicit instead of substituted and expanded.
- ``base`` -- ``LongProfileSolver``, what the long-profile solvers share.
- ``engine`` -- the implicit numerics they share, which know no physics: the BDF2
  weights and step-ratio limit, the damped Newton iteration, the per-row
  backward-Euler fallback that keeps a bound under BDF2, and step control
  (docs/PLAN-shared-engine.md).
- ``advection`` -- power-law nonlinear advection (stream-power incision); the
  outlet->upstream sweep. ``AdvectionSolver`` wraps it; the ``n = 1`` linear rung
  is implemented.

See docs/DESIGN-structure-and-naming.md.
"""

from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from fluvtree.solvers.base import LongProfileSolver
from fluvtree.solvers.advection import (
    AdvectionSolver, sweep_order, incise_n1_step, evolve_streampower_n1,
)

__all__ = ["DiffusionSolver", "FiniteVolumeSolver", "LongProfileSolver",
           "AdvectionSolver",
           "sweep_order", "incise_n1_step", "evolve_streampower_n1"]
