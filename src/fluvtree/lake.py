"""
A lake under normal flow: standing water behind an outlet (a sill).

A :class:`Lake` names its outlet, a node of the network (the sill). Its level
``L`` is the bed elevation of that node as it stands: the water rises to the sill
crest and no higher. Its extent is the connected set of nodes upstream of the
outlet, across confluences, whose bed lies below ``L``. The outlet node itself
is not in the lake: the face below it carries ordinary normal flow, so a sill of
alluvium can be cut down, and the lake falls with it.

The rule, applied by the :class:`~fluvtree.solvers.finite_volume.FiniteVolumeSolver`
on every face whose downstream node is in the lake: the downstream elevation in
the slope is the water surface where the bed is under it,

    S = (z_up - max(z_down, L)) / (dx * sinuosity) .

The river above the lake grades to the shoreline under normal flow, and loses
its velocity there at once. A lake cell's own outflow slope is adverse (its bed
is below ``L``), so, as anywhere on an adverse slope under normal flow, it passes
nothing on until it has filled to ``L``; it then becomes topset and passes the
flux on. The delta advances cell by cell with an abrupt foreset, and sediment is
conserved because the rule changes only the flux on each face, which leaves one
cell and enters the next. The ``max`` is rounded over a small band so that Newton
iteration stays smooth (``FiniteVolumeSolver.lake_band``).

The lake holds no water budget: the outlet always spills, so there are no
closed basins and no evaporation (later work). Under backwater the water surface
is solved for and a lake is the reach where it stands above the bed: a Lake is
then refused.

Lakes are added to a network with :meth:`RiverNetwork.add_lake`, and kept as
its graph attribute ``lakes``.
"""

import numpy as np


class Lake(object):
    """
    A lake held behind an outlet node, its level the bed elevation there.

    Parameters
    ----------
    outlet : (segment, node index)
        The outlet (sill): node ``node index`` (negative counts from the
        segment's downstream end) of segment ``segment``.
    """

    def __init__(self, outlet):
        seg, index = outlet
        self.outlet = (seg, int(index))

    def __repr__(self):
        return "Lake(outlet=%r)" % (self.outlet,)

    def level(self, network):
        """The lake level ``L`` [m]: the bed elevation of the outlet node now."""
        seg, index = self.outlet
        return float(np.asarray(network.get_segment_field(seg, "z"), float)[index])


def extent(outlet, z, upstream_of, below):
    """The nodes of a lake: walking upstream from node ``outlet`` (flat index)
    through ``upstream_of`` (node -> its upstream nodes), every node reached
    whose bed ``z`` is below ``below`` (the lake level, or the level plus a
    band); the walk stops at a node at or above it. Returns a list of flat
    node indices, the outlet excluded."""
    found, todo = [], list(upstream_of[outlet])
    while todo:
        i = todo.pop()
        if z[i] < below:
            found.append(i)
            todo.extend(upstream_of[i])
    return found
