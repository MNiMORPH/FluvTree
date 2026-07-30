"""
bedrock_core: detachment-limited bedrock-river incision (stream power).

Sibling to ``alluvial_core``. Where the alluvial engine solves a nonlinear
*diffusion* (transport-limited, symmetric implicit matrix), this solves the
stream-power *advection* equation

    dz/dt = U - K * Q**m * S**n          (S = downstream slope; discharge-based)

Its characteristics propagate *upstream* (knickpoints migrate up-network), so each
node depends only on its single downstream receiver: the implicit system is
triangular and solved in one outlet->upstream sweep (Braun & Willett, 2013,
*Geomorphology*), O(n) and unconditionally stable. This module implements the
``n = 1`` case (closed-form per node); ``n != 1`` (a Newton step per node) is a
later addition.

The sweep reuses FluvTree's graph directly -- the DiGraph already gives each node
its single downstream receiver and the outlet->upstream ordering, which is exactly
what FastScape's stack machinery computes for rasters. FluvTree has the network, so
only the ~triangular solver is new here.
"""

from .solver import sweep_order, incise_n1_step, evolve_streampower_n1

__all__ = ["sweep_order", "incise_n1_step", "evolve_streampower_n1"]
