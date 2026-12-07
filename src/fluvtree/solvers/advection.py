"""
n = 1 stream-power incision on a FluvTree network: the implicit outlet->upstream
sweep (Braun & Willett, 2013).

Implicit backward Euler for ``dz/dt = U - K Q**m S`` (``S`` = downstream slope,
discharge-based stream power). At a node ``i`` with downstream receiver ``r``:

    (z_i - z_i_old)/dt = U - K Q_i**m (z_i - z_r)/dx        (dx = x_r - x_i > 0)

which, using the *already-updated* receiver value ``z_r`` (the outlet->upstream
sweep), is closed-form and linear:

    z_i = (z_i_old + dt*U + c*z_r) / (1 + c),     c = dt*K*Q_i**m / dx

The receiver is the next node downstream within a reach; for a reach's last node it
is the first node of the downstream reach, or base level ``(x_bl, z_bl)`` at the
outlet. Because information flows upstream, sweeping reaches downstream-first and
nodes last-to-first means every receiver is solved before the node that needs it --
so it is exact in one pass, and unconditionally stable at any ``dt``.

State lives on the graph: ``x, z, Q`` per reach (edges), base level on the outlet
node. ``z`` arrays are mutated in place, so the graph is updated directly.

VERTICAL SOURCE TERM. ``dz/dt = source - K Q**m S``, where ``source`` is a rate
[m/s] on the bed: tectonic uplift or subsidence, and anything else that moves
the bed without being part of the incision term. It is composed exactly as
:mod:`fluvtree.solvers.diffusion` composes its own, so a forcing specified once
drives either solver:

    source = optional graph "source" field  +  source_rate argument  +  U

all three in m/s, all optional. ``U`` is the scalar shorthand kept from the
original interface; ``source_rate`` is the general per-segment form that
:func:`fluvtree.common.rates.broadcast_rate` produces, which is what makes
spatially variable uplift possible here. Note that a *sediment* source or sink
has no meaning for this solver -- detachment-limited incision carries no
sediment budget at all -- so only vertical bed motion belongs in it.
"""

import numpy as np
from scipy.linalg import solve_banded


def sweep_order(network):
    """
    Reaches in downstream-first (outlet -> upstream) order -- the valid sweep
    order, since ``walk_upstream`` visits a reach before its upstream neighbors.
    Topology is fixed, so this is computed once and reused.
    """
    mouth = network.mouth_segments()[0]
    return network.walk_upstream(mouth)


def _source_per_segment(network, order, source_rate, U):
    """Per-node vertical source rate [m/s] for each reach, as diffusion builds it.

    The optional graph ``"source"`` field, plus the ``source_rate`` argument
    (scalar or per-segment), plus the scalar ``U``. Returns a dict keyed by
    segment id so the sweep can index it the same way it indexes ``z_old``.
    """
    seg_index = {s: i for i, s in enumerate(network.segment_ids)}
    out = {}
    for s in order:
        n = len(network.get_segment_field(s, "x"))
        try:
            r = np.asarray(network.get_segment_field(s, "source"), float)
            r = np.broadcast_to(r, (n,)).astype(float, copy=True)
        except KeyError:
            r = np.zeros(n)
        if source_rate is not None:
            if np.isscalar(source_rate):
                r = r + float(source_rate)
            else:
                r = r + np.asarray(source_rate[seg_index[s]], float)
        out[s] = r + float(U)
    return out


def _K_per_segment(network, order, K):
    """Erodibility on every node, as a dict of arrays keyed by segment id.

    ``K`` is a scalar (uniform), one value or array per segment (in
    ``segment_ids`` order), or a callable ``K(x)``: the forms that
    :func:`fluvtree.common.rates.broadcast_rate` takes. Per-node values let
    erodibility follow the rock at each node, and may be changed between steps.
    """
    if np.isscalar(K):
        return {s: float(K) for s in order}
    from fluvtree.common.rates import broadcast_rate
    per = broadcast_rate(network, K)
    seg_index = {s: i for i, s in enumerate(network.segment_ids)}
    return {s: per[seg_index[s]] for s in order}


def incise_n1_step(network, order, K, m, U, dt, source_rate=None):
    """
    One implicit ``n = 1`` stream-power step over the network, in place on ``z``.

    ``K`` erodibility (scalar, per segment, or callable of ``x``; see
    :func:`_K_per_segment`), ``m`` discharge exponent, ``dt`` time step, ``order`` from
    :func:`sweep_order`. ``U`` is a scalar uplift rate and ``source_rate`` the
    general per-segment vertical source [m/s]; both are optional and they sum,
    together with an optional graph ``"source"`` field. See the module docstring.
    """
    outlet_node = network.edge_of(network.mouth_segments()[0])[1]
    z_bl = network.get_node_field(outlet_node, "z_bl")
    x_bl = network.get_node_field(outlet_node, "x_bl")

    # start-of-step elevations (the time term), snapshot before any node moves
    z_old = {s: network.get_segment_field(s, "z").copy() for s in order}
    src = _source_per_segment(network, order, source_rate, U)
    Kseg = _K_per_segment(network, order, K)

    for s in order:
        x = network.get_segment_field(s, "x")
        z = network.get_segment_field(s, "z")          # mutated in place == graph
        Q = network.get_segment_field(s, "Q")
        L = len(z)

        # receiver of this reach's downstream-most node: the downstream reach's
        # first node (already updated), or base level at the outlet
        d = network.downstream_segment(s)
        if d is None:
            z_end, x_end = z_bl, x_bl
        else:
            z_end = network.get_segment_field(d, "z")[0]
            x_end = network.get_segment_field(d, "x")[0]

        # each node's receiver is the next node down, so the reach is one upper
        # bidiagonal system, (1 + c_i) z_i - c_i z_(i+1) = z_old_i + dt src_i, with
        # z_end carried to the right of the last row; solved by back substitution
        # in compiled code (the node-by-node loop in Python was the whole cost)
        dxr = np.append(x[1:], x_end) - x
        c = dt * Kseg[s] * Q ** m / dxr
        rhs = z_old[s] + dt * src[s]
        rhs[-1] += c[-1] * z_end
        ab = np.empty((2, L))
        ab[0, 0] = 0.0
        ab[0, 1:] = -c[:-1]
        ab[1] = 1.0 + c
        z[:] = solve_banded((0, 1), ab, rhs)


def evolve_streampower_n1(network, K, m, U, dt, nt=1, source_rate=None):
    """Advance ``nt`` implicit ``n = 1`` stream-power steps of ``dt`` in place."""
    order = sweep_order(network)
    for _ in range(int(nt)):
        incise_n1_step(network, order, K, m, U, dt, source_rate=source_rate)


class AdvectionSolver(object):
    """
    Power-law nonlinear-advection solver (stream-power incision) on a
    :class:`RiverNetwork`, the object-oriented sibling of :class:`DiffusionSolver`.

    Implements the ``n = 1`` linear rung of ``dz/dt = U - K Q**m S**n`` via the
    implicit outlet->upstream sweep (celerity ``~ S**(n-1)`` is slope-independent at
    ``n = 1``, so the sweep is exact in one pass). ``n != 1`` (a Newton step per
    node) is a later addition. ``K`` erodibility (scalar, per segment, or callable of
    ``x``), ``m`` discharge exponent, ``U`` uplift rate (scalar). Topology is fixed, so the sweep order is cached once.
    """

    def __init__(self, network, K, m=0.5, U=0.0):
        self.network = network
        self.K = K
        self.m = m
        self.U = U
        self._order = sweep_order(network)

    def evolve(self, nt, dt, source_rate=None):
        """Advance ``nt`` implicit ``n = 1`` steps of ``dt`` [s], in place on the graph.

        ``source_rate`` is the optional per-segment vertical source [m/s], the
        same argument :meth:`fluvtree.solvers.diffusion.DiffusionSolver.evolve`
        takes."""
        for _ in range(int(nt)):
            incise_n1_step(self.network, self._order, self.K, self.m, self.U,
                           dt, source_rate=source_rate)
