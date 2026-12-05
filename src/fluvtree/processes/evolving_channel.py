"""
The evolving channel as a process: a channel and its floodplain as two stores
of bed material on a channel-and-floodplain step backwater, with the channel's
width its own state or held (:class:`~fluvtree.solvers.evolving_channel.EvolvingChannelSolver`).

The state is the network's: the valley floor ``z``, the ``thalweg``, the
channel width ``b``, the flow depth ``h``, and which cells have no channel. The
process reads it before every step and writes it after, so another process may
change any of it between steps.
"""

from fluvtree.processes.base import Process
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


class EvolvingChannel(Process):
    """
    A channel that evolves inside its floodplain.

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
    **solver_options
        Every other argument of :class:`EvolvingChannelSolver`
        (``k_n``, ``water_level``, ``intermittency``, ``sinuosity``,
        ``floodplain_manning_n``, ``floodplain_interaction``,
        ``stability_floor``, ``friction_fit``, ``junction``, ``hydraulics_form``,
        ``resume``, ...).
    """

    reads = ("x", "z", "Q", "B", "S0", "x_bl", "z_bl", "Q_s_0",
             "thalweg", "b", "h", "no_channel", "cut_without_channel", "b_engineered")
    writes = ("z", "thalweg", "b", "h", "no_channel", "cut_without_channel",
              "bank_height", "water_surface", "overbank", "Q_s_channel")

    def __init__(self, network=None, closure=None, Xi=None, k_w=None, width="dynamic",
                 tol=1e-6, **solver_options):
        if closure is None or Xi is None:
            raise TypeError("closure and Xi are required")
        self.closure = closure
        self._solver_arguments = dict(Xi=Xi, k_w=k_w, width=width, **solver_options)
        self._tol = tol
        self.solver = None
        super().__init__(network)

    def _on_bind(self):
        self.solver = EvolvingChannelSolver(self.network, self.closure,
                                            **self._solver_arguments)

    def step(self, dt, nt=1):
        """Advance ``nt`` steps of ``dt`` [s], in place on the graph."""
        self._require_bound()
        self.solver.evolve(nt=nt, dt=dt, tol=self._tol)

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
