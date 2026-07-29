"""
alluvial-core: the shared engine and transport closures for alluvial-river
long-profile evolution.

One numerical engine (network assembly, time stepping, Exner mass balance) plus a
swappable transport *closure* selects the model: gravel-bed (GRLP) or sand-bed
(SRLP) differ only in the closure. See ``closures`` for the seam and ``engine``
for the (currently single-reach) solver.
"""

from .closures import TransportClosure, GravelClosure, SandClosure
from ._engine import Segment, LongProfile, Network

__all__ = ["TransportClosure", "GravelClosure", "SandClosure",
           "Segment", "LongProfile", "Network"]
