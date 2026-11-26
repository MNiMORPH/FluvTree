"""
Channel width against valley width: the one place a channel width is chosen.

General to FluvTree, like the valley-storage geometry in :mod:`fluvtree.valley`: a
river cannot be wider than its valley whatever its bed is made of, so this carries
no transport or erosion physics. A closure *proposes* the width it would form on its
own; this module *selects* the channel width ``b`` from that proposal, the valley
width ``B``, and any width imposed from outside, and says where the flow is
wall-bound. The closure is then asked for its rate at that ``b``. A closure never
reads ``B`` and never limits a width.

Selection, in order:

1. an imposed channel width, where one is given (an engineered or otherwise known
   channel, narrower than or equal to its valley);
2. otherwise the width the closure proposes, limited to the valley width;
3. otherwise (the closure has no self-forming theory) the valley width.

See docs/DESIGN-general-width.md.
"""

import numpy as np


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
