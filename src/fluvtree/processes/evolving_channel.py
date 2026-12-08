"""
The evolving channel as a process: a channel and its floodplain as two stores
of bed material on a channel-and-floodplain step backwater, with the channel's
width its own state or held (:class:`~fluvtree.solvers.evolving_channel.EvolvingChannelSolver`).

The state is the network's: the valley floor ``z``, the ``thalweg``, the
channel width ``b``, the flow depth ``h``, and which cells have no channel. The
process reads it before every step and writes it after, so another process may
change any of it between steps. So are the sources of bed material, the
segment fields ``source``, ``channel_source``, ``floodplain_source`` and
``source_channel_fraction`` (``network.set_source`` and its siblings).
"""

from fluvtree.processes.base import Process
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


class EvolvingChannel(Process):
    """
    A channel that evolves inside its floodplain. By default the floodplain has
    relief (``floodplain_relief``, 0.1 m) and every cell keeps a channel at least
    that deep and 20 times as wide (the relief floor, ``relief_floor``);
    ``floodplain_relief=0`` gives a flat floodplain, on which channels fill, are
    erased and form.

    Parameters
    ----------
    network : RiverNetwork, optional
        Canonical network carrying ``x, z, Q, B`` (edges; ``z`` is the valley
        floor), at each head node a supply ``Q_s_0`` (or the network-level
        ``Q_s_0``, a graph attribute, for every head) or a slope ``S0``, and
        ``x_bl``/``z_bl`` (outlet node); all read before every step. A supply
        enters as a flux; a slope gives the supply of normal flow at the
        head's discharge of the step. Omit to bind later via a
        :class:`FluvTree` model or :class:`Scheduler`.
    closure : TransportClosure
        The physics (e.g. ``GravelClosure`` or ``SandClosure``).
    Xi : float
        Fraction of the sediment in transport that exchanges with the banks.
    k_w : float
        Widening coefficient [m/(Pa s)]; needed with ``width="dynamic"``.
    width : "dynamic" or "fixed", optional
        ``"fixed"``: the width of every node is the segment field
        ``b_engineered``.
    tol : float, optional
        Convergence tolerance of each step [m] (default ``1e-6``).
    uplift : scalar, per-segment, or callable, optional
        Vertical motion of the valley floor [m/s], positive up: a scalar, one
        value or array per segment, or a function of ``x``
        (:func:`fluvtree.common.rates.broadcast_rate`), as for
        :class:`~fluvtree.processes.alluvial.GravelBed`. It raises the
        thalweg and the floodplain alike (the material it brings is shared
        by width) and is a source of bed material in both balances, solved
        inside the step. It is the process's and is not written to the
        network.
    source_sink : scalar, per-segment, or callable, optional
        A further rate of the same form and meaning, added to ``uplift``.
        Material given to the channel or to the floodplain alone, or shared
        otherwise than by width, is set on the network
        (``network.set_channel_source``, ``network.set_floodplain_source``,
        ``network.set_source(rate, channel_fraction=...)``).
    **solver_options
        Every other argument of :class:`EvolvingChannelSolver`
        (``k_n``, ``water_level``, ``intermittency``, ``sinuosity``,
        ``floodplain_manning_n``, ``floodplain_interaction``,
        ``stability_floor``, ``friction_fit``, ``junction``, ``hydraulics_form``,
        ``resume``, ``max_parts``, ``floodplain_relief``, ``relief_floor``, ...).
    """

    reads = ("x", "z", "Q", "B", "S0", "x_bl", "z_bl", "Q_s_0",
             "thalweg", "b", "h", "Q_of_h", "no_channel", "cut_without_channel", "b_engineered",
             "source", "channel_source", "floodplain_source", "source_channel_fraction")
    writes = ("z", "thalweg", "b", "h", "Q_of_h", "no_channel", "cut_without_channel",
              "bank_height", "water_surface", "overbank", "Q_s_channel")

    def __init__(self, network=None, closure=None, Xi=None, k_w=None, width="dynamic",
                 tol=1e-6, uplift=None, source_sink=None, **solver_options):
        if closure is None or Xi is None:
            raise TypeError("closure and Xi are required")
        self.closure = closure
        self._solver_arguments = dict(Xi=Xi, k_w=k_w, width=width, **solver_options)
        self._tol = tol
        self._uplift = uplift
        self._source_sink = source_sink
        self.solver = None
        super().__init__(network)

    def _on_bind(self):
        self.solver = EvolvingChannelSolver(self.network, self.closure,
                                            **self._solver_arguments)

    def step(self, dt, nt=1):
        """Advance ``nt`` steps of ``dt`` [s], in place on the graph."""
        self._require_bound()
        self.solver.evolve(nt=nt, dt=dt, tol=self._tol, source_rate=self._source_rate())

    def _source_rate(self):
        """``uplift`` and ``source_sink`` summed, one array per segment [m/s],
        or None where neither is given."""
        from fluvtree.common.rates import broadcast_rate
        total = None
        for spec in (self._uplift, self._source_sink):
            if spec is None:
                continue
            rate = broadcast_rate(self.network, spec)
            total = rate if total is None else [a + c for a, c in zip(total, rate)]
        return total

    def set_supply_from_slope(self, S0, head=None):
        """Give the channel head of head segment ``head`` (default: every
        head) the sediment supply that the slope ``S0`` passes under normal
        flow at the discharge it now carries (the solver's own conversion,
        :meth:`~fluvtree.solvers.base.LongProfileSolver.supply_from_slope`),
        once, and write it to the network as that head's ``Q_s_0``
        (:meth:`~fluvtree.network.RiverNetwork.set_Q_s_0`, which removes the
        head's ``S0``). The supply is then held as the discharge changes.
        Returns the supplies, head segment -> [m3/s]."""
        self._require_bound()
        supplies = self.solver.supply_from_slope(S0, head)
        for seg, Q_s_0 in supplies.items():
            self.network.set_Q_s_0(Q_s_0, head=seg)
        return supplies

    def solve_flow(self, **options):
        """The steady flow on the present bed, banks and widths
        (:meth:`EvolvingChannelSolver.solve_flow`)."""
        self._require_bound()
        return self.solver.solve_flow(**options)
