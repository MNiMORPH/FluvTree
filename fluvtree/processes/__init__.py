"""
FluvTree processes: physical models that read named fields off the canonical
network graph and write them back. A process owns no state; the graph does.

See docs/fluvtree-engine-architecture.md.
"""

from .grlp_process import GRLPProcess, build_grlp_network
from .alluvial_process import AlluvialProcess, GravelProcess, SandProcess
from .bedrock import FixedBedProcess
from .stream_power import StreamPowerProcess
from .explicit_rule import ExplicitRule
from .transport_limited import TransportLimitedRate, default_k_Qs

# Physics-neutral name for the graph builder (it just stamps x/z/Q/B + boundaries
# onto a RiverNetwork; not GRLP-specific).
build_network = build_grlp_network

__all__ = ["AlluvialProcess", "GravelProcess", "SandProcess",
           "FixedBedProcess", "StreamPowerProcess",
           "GRLPProcess", "build_grlp_network", "build_network",
           "ExplicitRule", "TransportLimitedRate", "default_k_Qs"]
