"""
FluvTree io: *loading* networks from data (see docs/DESIGN-structure-and-naming.md).

- :func:`network_from_dem` -- the channels of a DEM above a drainage-area
  threshold, routed with richdem (Priority-Flood + epsilon, D8) by default;
- :func:`from_rivernetworkx` -- any rivernetworkx graph (AW's r.fluvial: from
  GRASS ``v.stream.network``/``rivernetworkx.grass_io``, a node-link JSON, or
  :func:`network_from_dem`'s own records) as a RiverNetwork;
- :func:`valley_floor_mask` -- the raster cells within half a width of the
  channel, the cells a FluvTree network owns in a coupled raster model;
- :class:`RasterSpec` -- where the raster lies, and its DEM and Landlab indices.

rasterio, richdem and rivernetworkx are optional: imported where used.
"""

from fluvtree.io.dem import (RasterSpec, network_from_dem, outlet_on_path, read_dem,
                             stream_records)
from fluvtree.io.graph import check_segment_lengths, from_rivernetworkx
from fluvtree.io.mask import valley_floor_mask

__all__ = ["RasterSpec", "network_from_dem", "outlet_on_path", "read_dem", "stream_records",
           "from_rivernetworkx", "check_segment_lengths", "valley_floor_mask"]
