"""
alluvial_core: the power-law nonlinear-diffusion template for alluvial-river
long-profile evolution.

One implicit solver on the shared network plus a swappable transport *closure*
selects the model: gravel-bed (GRLP) and sand-bed (SRLP) rivers differ only in the
closure. ``closures`` is the plug socket (the ``TransportClosure`` interface);
``solver`` (``NetworkDiffusionSolver``) walks the shared ``RiverNetwork`` directly
and builds no parallel engine object. The concrete gravel/sand closures live
*outside* this package, in the thin ``gravel``/``sand`` modules that depend on it.
"""

from .closures import TransportClosure, GravelClosure, SandClosure
from .solver import NetworkDiffusionSolver

__all__ = ["TransportClosure", "GravelClosure", "SandClosure",
           "NetworkDiffusionSolver"]
