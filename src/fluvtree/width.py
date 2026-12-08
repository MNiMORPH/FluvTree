"""
Channel width against valley width: the one place a channel width is chosen.

General to FluvTree, like the valley-storage geometry in :mod:`fluvtree.valley`: a
river cannot be wider than its valley whatever its bed is made of, so this carries
no transport or erosion physics. A closure *proposes* the width it would form on its
own; this module *selects* the channel width ``b`` from that proposal, the valley
width ``B``, and any width imposed from outside, and says where the flow is
wall-bound. The closure is then asked for its rate at that ``b``. The closures'
transport laws never read ``B`` and never limit a width; the one place where the
width selected here meets the flux of its regime is
``TransportClosure.width_and_flux_in_valley``, which both long-profile solvers use.

Selection, in order:

1. an imposed channel width, where one is given (an engineered or otherwise known
   channel, narrower than or equal to its valley);
2. otherwise the width the closure proposes, limited to the valley width;
3. otherwise (the closure has no self-forming theory) the valley width.

See docs/DESIGN-general-width.md.
"""

import numpy as np


def mean_excess(e, half_range):
    """
    Mean of ``max(e', 0)`` for ``e'`` spread evenly over ``e - half_range`` to
    ``e + half_range``.

    This is the average, along one grid cell, of the amount by which a self-formed
    width exceeds the valley width when that excess ``e`` varies linearly across the
    cell by ``2 * half_range``. A cell that holds the place where a channel meets its
    valley walls is partly wall-bound; subtracting this mean from the self-formed
    width gives the cell's mean channel width, the mean of ``min(b_self, B)``. Unlike
    ``max(e, 0)`` it has a continuous first derivative, and it returns to ``max(e, 0)``
    as the cell shrinks.
    """
    e = np.asarray(e, dtype=float)
    d = np.asarray(half_range, dtype=float) + 0.0 * e
    safe = np.where(d > 0, d, 1.0)
    inside = (d > 0) & (np.abs(e) < d)
    return np.where(inside, (e + safe) ** 2 / (4.0 * safe), np.maximum(e, 0.0))


def select_channel_width(B, proposed=None, imposed=None, valley_confined=True):
    """
    Select the channel width ``b`` and flag where the flow is wall-bound.

    Parameters
    ----------
    B : array_like
        Valley width [m].
    proposed : array_like, optional
        The width the closure would form on its own [m]. ``None`` if the closure has
        no self-forming theory; the channel then fills the valley.
    imposed : array_like, optional
        A channel width set from outside [m]; ``nan`` wherever none is imposed.
        It takes precedence over ``proposed``. It may not exceed ``B``.
    valley_confined : bool, optional
        ``True`` (default): the channel honors its valley, ``b <= B``. ``False``:
        the proposed width is used unlimited (the GRLP and SRLP behavior), so ``b``
        may exceed ``B`` and nothing is flagged as wall-bound.

    Returns
    -------
    b : ndarray
        Channel width [m], the shape of ``B`` broadcast against the other inputs.
    wall_bound : ndarray of bool
        ``True`` where the channel has reached its valley walls (``b == B``).
    """
    B = np.asarray(B, dtype=float)
    if proposed is None:
        b = B.copy()
    else:
        proposed = np.asarray(proposed, dtype=float)
        b = np.minimum(proposed, B) if valley_confined else proposed + 0.0 * B
    if imposed is not None:
        imposed = np.asarray(imposed, dtype=float) + 0.0 * b
        given = np.isfinite(imposed)
        if np.any(imposed[given] > (B + 0.0 * b)[given]):
            raise ValueError("an imposed channel width exceeds the valley width")
        b = np.where(given, imposed, b)
    wall_bound = (b >= B) if valley_confined else np.zeros(np.shape(b), dtype=bool)
    return b, wall_bound
