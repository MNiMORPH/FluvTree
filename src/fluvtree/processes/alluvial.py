"""
Physics-named long-profile processes: a transport closure on a long-profile solver.

``DiffusionProcess`` drives a long-profile solver directly on the canonical
:class:`RiverNetwork`: the solver walks the graph's own ``x, z, Q, B`` fields,
topology, and boundaries -- there is no separate engine object to build and no
``z`` to pull/push, because the solver reads and writes the graph in place. The
transport **closure** selects the physics; ``GravelBed`` and ``SandBed`` are thin
presets.

**The river honors its valley width by default** (``valley_confined=True``): the
:class:`FiniteVolumeSolver` lets the channel take its self-formed width until that
would exceed the valley width ``B``, where the flow becomes wall-bound.
``valley_confined=False`` returns to GRLP and SRLP -- the :class:`DiffusionSolver`,
with the self-formed hydraulic geometry everywhere, even where it exceeds the valley
width -- and says so in a warning. With ``backwater`` the unconfined river runs
on the :class:`FiniteVolumeSolver`, each section taking the self-formed width at
its own friction slope. See docs/DESIGN-general-width.md.

**Rock under the alluvium.** Given ``rock_K``, the river runs on rock (the
network's segment field ``z_floor``) that it can cut: the alluvium and the rock
are solved together by the :class:`FiniteVolumeSolver`, with
``valley_confined=False`` as well as ``True``. Bare rock is stream-power incision
(``StreamPower``), thick alluvium the alluvial river alone, and ``rock_K = 0`` a
fixed floor (``FixedBed`` under the alluvium); any mix of the three along the
network is one solve.

**Lakes under normal flow.** A lake added to the network
(``network.add_lake(outlet=(segment, node))``, :mod:`fluvtree.lake`) stands at
the bed of its outlet node; the river grades to its level and builds a delta
into it. It is solved by the :class:`FiniteVolumeSolver`, confined or not
(``valley_confined=False`` with a lake takes that solver, as with the hydraulic
radius); not with ``backwater``, ``width_mode`` or rock.

"Gravel"/"sand" are conventional shorthand -- the real discriminators are bank
stability (noncohesive grain-threshold vs cohesive mud banks) and form drag; see
the naming note in ``fluvtree.closures``.

This is the in-tree counterpart to :class:`GRLP`, which wraps the external
published ``grlp`` for cross-validation. Here the solver lives inside FluvTree and
a closure picks the model, so gravel and sand are the *same* process.

Time integration is **BDF2** (second-order, as in GRLP), self-started with one
lower-order step. Confined, each step is solved by damped Newton iteration to
``tol``. Unconfined, the nonlinear conductance is relinearized by Picard iteration:
by default iterate-to-convergence (``tol``) -- GRLP's default; pass ``niter`` for a
fixed count instead. Note sand still needs a sloped initial ``z`` (its conductance
is singular at ``S = 0``; see the parked issue).
"""

import copy
import warnings

from fluvtree.processes.base import Process
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from fluvtree.hydraulics import (
    GraduallyVariedFlow, CompoundChannelFlow, BackwaterWarning,
    ShortReachNormalOutletWarning,
)
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure


class UnconfinedValleyWarning(UserWarning):
    """Issued when a process is set up with ``valley_confined=False``."""


UNCONFINED_MESSAGE = (
    "valley_confined=False: all long-profile evolution will be calculated using a "
    "self-formed river hydraulic geometry, even where it exceeds the valley width. "
    "No check will be made.")


class DiffusionProcess(Process):
    """
    Long-profile evolution with a transport closure.

    Parameters
    ----------
    network : RiverNetwork, optional
        Canonical network carrying ``x, z, Q, B`` (edges), at each head node a
        slope ``S0`` or a supply ``Q_s_0`` (or the network-level ``Q_s_0``, a
        graph attribute, for every head), and ``x_bl``/``z_bl`` (outlet node);
        all read before every step. Unconfined (GRLP's form) a supply is the
        head slope that passes it at the step's discharge; confined, a supply
        enters as a flux. Omit to bind later via a :class:`FluvTree` model or
        :class:`Scheduler`.
    closure : TransportClosure
        The physics (e.g. ``GravelClosure`` or ``SandClosure``).
    valley_confined : bool, optional
        ``True`` (default): the channel honors its valley width (the
        :class:`FiniteVolumeSolver`). The closure must then be able to say what
        width it would form, so a gravel-bed river needs its grain size ``D``.
        ``False``: the self-formed hydraulic geometry everywhere, as in GRLP and
        SRLP (the :class:`DiffusionSolver`), with a warning; no check is made
        against the valley width. With rock (``rock_K``), ``hydraulic_radius`` or
        ``backwater``, the :class:`FiniteVolumeSolver` with
        ``valley_confined=False``.
    hydraulic_radius : bool, optional (on ``GravelBed`` and ``SandBed``)
        Use the hydraulic radius of a rectangular channel in place of the flow depth
        in the flow resistance and the bed stress (see ``fluvtree.closures.base``).
        Default: ``True`` for a river confined by its valley under normal flow;
        ``False`` with ``valley_confined=False`` (GRLP and SRLP use the depth) and
        with ``backwater`` (without a floodplain), where ``True`` may be asked
        for: the self-formed channel at each section's depth on the hydraulic
        radius, limited by the valley width (see
        :meth:`~fluvtree.closures.base.TransportClosure.self_formed_at_depth`).
        ``True`` with ``valley_confined=False`` is GRLP
        or SRLP on the hydraulic radius: the self-formed channel everywhere, its
        transport no longer a power law in the slope, solved by Newton on the
        :class:`FiniteVolumeSolver` (``tol`` default ``1e-6``; no ``niter`` or
        ``gravel_attrition``).
    backwater : bool, optional
        ``False`` (default): normal flow, the friction slope equal to the bed slope.
        ``True``: gradually varied flow by the standard step method
        (:class:`~fluvtree.hydraulics.GraduallyVariedFlow`), with the bed and the
        water surface solved together in each step. With ``valley_confined=False``
        (GRLP and SRLP) every section takes the width that the self-formed law
        gives at its own friction slope, with no valley to limit it, and the
        friction slope that holds its banks at threshold (``h S_f`` fixed); at
        normal depth this is the unconfined normal-flow channel. In a backwater
        that width narrows as the water deepens (``b ~ h**(-7/6)``; see
        :mod:`fluvtree.hydraulics`, "Known error"). Unconfined, no ``floodplain``,
        ``hydraulic_radius``, ``niter`` or ``gravel_attrition``, and a gravel-bed
        river needs ``D``. Writes the fields ``h`` (flow depth) and
        ``water_surface``.
    floodplain : bool, optional
        With ``backwater``: the flow runs in a channel of given width and bank
        height with a flat floodplain beside it
        (:class:`~fluvtree.hydraulics.CompoundChannelFlow`); water above the bank
        tops is overbank flow, and only the channel's share moves bed material.
        ``floodplain_manning_n`` gives the floodplain its own roughness, and
        ``floodplain_interaction="debord"`` adds the Debord formula for the drag
        of the floodplain flow on the channel flow.
    water_level : float, "normal" or callable, optional
        With ``backwater``: the water-surface elevation at base level [m], or
        ``"normal"`` for normal depth at the outlet. It is the network's field
        ``water_surface_bl`` (``network.set_water_surface_bl``,
        ``network.set_normal_flow_bl``); given here, it is written there. It
        has no default: with ``backwater`` one of the two must give it. With
        ``"normal"``, a self-formed channel should be longer than one backwater
        length (normal depth over bed slope at the outlet); a shorter one is
        allowed and gets a
        :class:`~fluvtree.hydraulics.ShortReachNormalOutletWarning`.
        A callable is that elevation as a function of the network's time [s],
        a lake or a sea that rises and falls: taken at the end of every step
        and written to the network (at binding, its value at the network's
        time). It is independent of ``base_level``. The attribute holds the
        callable (else ``None``) and may be reset between steps.
    tol : float, optional
        Convergence tolerance of each step [m]. Confined (default ``1e-6``): the
        sediment imbalance of a cell, as the bed-elevation change it would cause.
        Unconfined (default ``1e-4``): Picard iterates until
        ``max|z_k - z_{k-1}| < tol``; ignored when ``niter`` is given. Unconfined
        with rock, ``hydraulic_radius`` or ``backwater``: as confined.
    niter : int, optional
        Unconfined only: a fixed number of Picard iterations per step instead of
        iterating to ``tol`` (matches GRLP's ``set_niter``; useful for bit-for-bit
        comparison).
    gravel_attrition : float, optional
        Turn on Sternberg downstream fining of the gravel load: the fractional load
        loss per km (``fluvtree.common.gravel_attrition``). Off by default. The
        fining sink relinearizes each Picard iterate. Unconfined, or with a
        ``width_mode`` under normal flow: the sink is written for the diffusion
        solver.
    width_mode : {None, "valley", "capped"}, optional
        How the channel meets its valley walls. ``None`` (default): the solver
        chosen by ``valley_confined``. ``"valley"``: the flow fills the valley
        (``B``) wall to wall. ``"capped"``: the channel self-forms until its width
        reaches the valley walls, then is wall-bound, so the regime follows
        discharge and slope node by node. Needs a closure with a fixed-width law
        and ``valley_confined=True``. Under normal flow, the valley-wall width
        modes of the :class:`DiffusionSolver` (its conservative face-flux
        assembly, with the optional bedrock floor) in place of the
        :class:`FiniteVolumeSolver`, by Picard iteration as unconfined: ``tol``
        default ``1e-4``, ``niter`` allowed. With ``backwater``, both are rules
        the backwater solver already applies, and they name it: ``"capped"`` is
        its default (the self-formed width at the friction slope of the varied
        flow, limited by the valley), and ``"valley"`` is the closure with no
        self-formed width, so the channel fills the valley (as an imposed
        ``b_engineered = B`` does); Newton as confined, ``tol`` default ``1e-6``,
        no ``niter`` or ``gravel_attrition``. Not with ``floodplain``.
    rock_K : scalar, per-segment, or callable, optional
        The erodibility ``K`` of rock under the alluvium, in ``dz_r/dt = U -
        K Q**m S exp(-h/H)``, cut only where the surface runs downhill (see
        :class:`FiniteVolumeSolver`; with ``backwater``, ``S`` is the friction
        slope of the section); ``0`` is a fixed floor. ``None``
        (default): no rock. With rock, the network must carry the segment field
        ``z_floor`` (the rock surface), ``uplift`` raises the rock and the
        alluvium on it, and ``source_sink`` is a source of alluvium. The
        attribute may be reset between steps, as ``StreamPower.K``, so that
        erodibility can follow the rock at each node's elevation. Normal flow
        or ``backwater``; no ``width_mode``, ``niter`` or ``gravel_attrition``.
    rock_m : float, optional
        With rock: the discharge exponent ``m`` (default 0.5).
    rock_discharge : str, optional
        With rock: the segment field the rock law takes as its ``Q`` (default
        ``"Q"``; ``"A"`` for a law fitted on drainage area).
    floor_scale : float, optional
        With rock: the thickness of alluvium ``H`` [m] over which cover shuts
        off incision and bare rock shuts off transport. Required with rock.
    base_level : callable, optional
        On the :class:`FiniteVolumeSolver`: the bed elevation at base level as a
        function of the network's time [s], taken at the end of every step. A
        ``z_bl`` set on the network before each step, at its value at the step's
        end, gives the same steps under normal flow. With ``backwater``, the
        water surface at base level goes with the bed there: a ``water_level``
        given as an elevation moves by what the bed at base level moves (the
        depth of water there is held; on the network, ``water_surface_bl``
        moves with ``z_bl``), and ``"normal"`` takes the bed slope to the moved
        base level; a ``water_level`` in time follows its own history instead.
        The attribute may be reset between steps.
    step_control : bool, optional
        On the :class:`FiniteVolumeSolver` (confined, or with rock,
        ``hydraulic_radius`` or ``backwater``): whether each step may be covered in
        shorter steps where Newton does not converge (default ``True``; see
        :meth:`FiniteVolumeSolver.evolve`). ``False`` takes exactly one step per
        ``dt`` (with a warning where it does not converge).
    """

    reads = ("x", "z", "Q", "B", "S0", "Q_s_0", "x_bl", "z_bl", "b_engineered",
             "z_floor")
    #: ``b`` and ``wall_bound`` are written when the river is confined by its valley
    #: ``h`` and ``water_surface`` are written with ``backwater``; ``z_floor``
    #: with rock (and ``z_bl`` with ``base_level``; ``water_surface_bl`` with
    #: ``base_level`` and ``backwater``, or with ``water_level`` in time)
    writes = ("z", "b", "wall_bound", "h", "water_surface", "z_floor", "z_bl",
              "water_surface_bl")

    def __init__(self, network=None, closure=None, tol=None, niter=None,
                 gravel_attrition=None, uplift=None, source_sink=None,
                 valley_confined=True, backwater=False, water_level=None,
                 floodplain=False, floodplain_manning_n=None,
                 floodplain_interaction=None, width_mode=None, rock_K=None,
                 rock_m=0.5, rock_discharge="Q", floor_scale=None,
                 base_level=None, step_control=True):
        self.closure = closure
        self.step_control = bool(step_control)
        self.rock_K, self.base_level = rock_K, base_level
        # the water surface at base level in time; else it is the network's
        self.water_level = water_level if callable(water_level) else None
        if self.water_level is not None and backwater:
            water_level = None                # written to the network at binding
        self._rock = None if rock_K is None else dict(
            floor_scale=floor_scale, rock_m=rock_m, rock_discharge=rock_discharge)
        if self._rock is not None:
            if floor_scale is None:
                raise ValueError("rock under the alluvium (rock_K) needs floor_scale")
            if width_mode is not None or niter is not None \
                    or gravel_attrition is not None:
                raise NotImplementedError(
                    "rock under the alluvium is solved by the FiniteVolumeSolver: "
                    "no width_mode, niter or gravel_attrition")
        self.valley_confined = bool(valley_confined)
        self.backwater = bool(backwater)
        self._hydraulics = None
        self._width_mode = width_mode
        if width_mode is not None:
            if width_mode not in ("valley", "capped"):
                raise ValueError("width_mode must be None, 'valley' or 'capped'")
            if not self.valley_confined:
                raise ValueError(
                    "width_mode sets how the channel meets its valley walls and "
                    "needs valley_confined=True")
            if floodplain:
                raise NotImplementedError(
                    "width_mode with floodplain=True: the channel beside a "
                    "floodplain has one width per node, set when the process is "
                    "bound, so it cannot meet the valley walls as the slope "
                    "changes ('capped'), and a channel that fills its valley "
                    "('valley') leaves no floodplain. Use floodplain=True without "
                    "width_mode, or width_mode with backwater and no floodplain")
            if self.backwater:
                # the backwater solver's own width rule under another name:
                # "capped" is its default (the self-formed width, from the
                # friction slope of the varied flow, limited by the valley), and
                # "valley" is a closure with no self-formed width, which fills
                # the valley (fluvtree.width); no second implementation
                if niter is not None or gravel_attrition is not None:
                    raise NotImplementedError(
                        "width_mode with backwater is solved by the "
                        "FiniteVolumeSolver (bed and depth by Newton): no niter "
                        "or gravel_attrition")
                if width_mode == "valley":
                    self.closure = copy.copy(closure)
                    self.closure.self_formed = False
                self._width_mode = None
        # the self-formed channel of GRLP or SRLP on the hydraulic radius in
        # place of the depth: no longer a power law in S, so Newton on the
        # FiniteVolumeSolver (unconfined) in place of Picard on the
        # DiffusionSolver
        self._unconfined_rh = (getattr(closure, "hydraulic_radius", False)
                               and not self.valley_confined)
        if self._unconfined_rh and (niter is not None or gravel_attrition is not None):
            raise NotImplementedError(
                "hydraulic_radius=True with valley_confined=False is solved by the "
                "FiniteVolumeSolver: no niter or gravel_attrition")
        if self.backwater:
            if not self.valley_confined:
                # the self-formed channel everywhere, at the friction slope of
                # each section: the FiniteVolumeSolver with hydraulics, unconfined
                if floodplain:
                    raise ValueError(
                        "floodplain=True puts a floodplain of width B - b beside "
                        "the channel and needs valley_confined=True; unconfined, "
                        "the channel has no valley to share")
                if self._unconfined_rh:
                    raise NotImplementedError(
                        "backwater with valley_confined=False takes the flow depth "
                        "of the self-formed channel (its banks at threshold, h S_f "
                        "fixed); with the hydraulic radius that relation is not "
                        "written. Use hydraulic_radius=False")
                if niter is not None or gravel_attrition is not None:
                    raise NotImplementedError(
                        "backwater with valley_confined=False is solved by the "
                        "FiniteVolumeSolver: no niter or gravel_attrition")
                if closure.self_formed:
                    try:
                        closure.channel_width(1.0, 1.0e-3)
                    except ValueError as err:
                        raise ValueError(
                            "backwater needs the width and depth of the self-formed "
                            "channel, and the closure cannot give them (%s). Supply "
                            "what it needs (for a gravel-bed river, the grain size "
                            "D)." % err) from None
            self._hydraulics = (
                CompoundChannelFlow(water_level,
                                    floodplain_manning_n=floodplain_manning_n,
                                    floodplain_interaction=floodplain_interaction)
                if floodplain else GraduallyVariedFlow(water_level))
        elif floodplain:
            raise ValueError("floodplain=True needs backwater=True")
        elif water_level is not None:
            warnings.warn("water_level is ignored without backwater=True: the flow "
                          "is taken as normal flow", BackwaterWarning, stacklevel=3)
        if self._width_mode is not None:
            # Picard on the diffusion solver's face-flux assembly
            self._tol = None if niter is not None else (1.0e-4 if tol is None
                                                        else tol)
        elif self.valley_confined:
            if niter is not None:
                raise ValueError(
                    "niter (a fixed number of Picard iterations) applies only with "
                    "valley_confined=False")
            if gravel_attrition is not None:
                raise NotImplementedError(
                    "gravel attrition is written for the self-formed channel; use "
                    "valley_confined=False")
            if self.closure.self_formed:
                try:
                    closure.channel_width(1.0, 1.0e-3)
                except ValueError as err:
                    raise ValueError(
                        "a river confined by its valley needs the width it would "
                        "form on its own, and the closure cannot give it (%s). "
                        "Supply what it needs (for a gravel-bed river, the grain "
                        "size D), or set valley_confined=False." % err) from None
            self._tol = 1.0e-6 if tol is None else tol
        else:
            warnings.warn(UNCONFINED_MESSAGE, UnconfinedValleyWarning, stacklevel=3)
            if self._rock is not None or self._unconfined_rh or self.backwater:
                self._tol = 1.0e-6 if tol is None else tol      # Newton, as confined
            else:
                self._tol = None if niter is not None else (1.0e-4 if tol is None
                                                            else tol)
        if not self.step_control and self._rock is None and not self._unconfined_rh \
                and not self.backwater \
                and (self._width_mode is not None or not self.valley_confined):
            raise ValueError("step_control applies to the FiniteVolumeSolver "
                             "(valley_confined=True with no width_mode, or "
                             "rock or backwater)")
        self._niter = 3 if niter is None else int(niter)
        self._niter_given, self._tol_given = niter, tol
        self._gravel_attrition = gravel_attrition
        self._uplift = uplift
        self._source_sink = source_sink
        self.solver = None
        super().__init__(network)

    def _on_bind(self):
        if self.water_level is not None and self.backwater:
            self.network.set_water_surface_bl(self.water_level(
                self.network.graph.graph.get("t", 0.0)))
        if self._rock is not None:
            self.solver = FiniteVolumeSolver(self.network, self.closure,
                                             valley_confined=self.valley_confined,
                                             hydraulics=self._hydraulics,
                                             **self._rock)
        elif self._unconfined_rh:
            self.solver = FiniteVolumeSolver(self.network, self.closure,
                                             valley_confined=False)
        elif self._hydraulics is not None and not self.valley_confined:
            # backwater on GRLP's or SRLP's own channel (a Lake is then refused
            # by the solver, as with backwater confined)
            self.solver = FiniteVolumeSolver(self.network, self.closure,
                                             valley_confined=False,
                                             hydraulics=self._hydraulics)
        elif self.network.lakes and self._width_mode is None \
                and not self.valley_confined:
            # a lake under GRLP's own channel: its rule is written for the
            # finite-volume solver, so GRLP's flux on it, solved by Newton
            if self._niter_given is not None or self._gravel_attrition is not None:
                raise NotImplementedError(
                    "a Lake with valley_confined=False is solved by the "
                    "FiniteVolumeSolver: no niter or gravel_attrition")
            self._tol = 1.0e-6 if self._tol_given is None else self._tol_given
            self.solver = FiniteVolumeSolver(self.network, self.closure,
                                             valley_confined=False)
        elif self._width_mode is not None:
            self.solver = DiffusionSolver(self.network, self.closure,
                                          width_mode=self._width_mode)
        elif self.valley_confined:
            self.solver = FiniteVolumeSolver(self.network, self.closure,
                                             hydraulics=self._hydraulics)
        else:
            self.solver = DiffusionSolver(self.network, self.closure)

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

    def _water_level_in_time(self):
        """The water surface at base level as a function of time, where one is
        given and the flow is solved for (``backwater``)."""
        return self.water_level if self.backwater else None

    def _static_source_rate(self, uplift=True):
        """Sum the static per-node forcings (uplift + distributed source/sink) into
        one ``source_rate`` for the solver, or ``None`` if neither is set. With
        ``uplift=False``, the source/sink alone (with rock, uplift moves the rock)."""
        from fluvtree.common.rates import broadcast_rate
        nseg = len(self.network.segment_ids)
        total = None
        for spec in (self._uplift if uplift else None, self._source_sink):
            if spec is None:
                continue
            contrib = broadcast_rate(self.network, spec)
            if total is None:
                total = [c.copy() for c in contrib]
            else:
                total = [total[si] + contrib[si] for si in range(nseg)]
        return total

    def step(self, dt, nt=1):
        """Advance the long profile ``nt`` steps of ``dt`` [s], in place on the graph."""
        self._require_bound()
        if self._rock is not None:
            from fluvtree.common.rates import broadcast_rate
            self.solver.rock_K = broadcast_rate(self.network, self.rock_K)
            self.solver.evolve(nt=nt, dt=dt, tol=self._tol,
                               source_rate=self._static_source_rate(uplift=False),
                               uplift=None if self._uplift is None
                               else broadcast_rate(self.network, self._uplift),
                               base_level=self.base_level,
                               water_level=self._water_level_in_time(),
                               step_control=self.step_control)
            return
        source_rate = self._static_source_rate()
        if self.network.lakes and not isinstance(self.solver, FiniteVolumeSolver):
            raise ValueError(
                "the network carries a Lake, and this process was bound to it "
                "with the DiffusionSolver (width_mode, or a Lake added after the "
                "process was built with valley_confined=False). A Lake needs the "
                "FiniteVolumeSolver: add it before building the process, and "
                "use no width_mode under normal flow")
        if self.base_level is not None and not isinstance(
                self.solver, FiniteVolumeSolver):
            raise NotImplementedError(
                "base_level needs the FiniteVolumeSolver (valley_confined=True, no "
                "width_mode under normal flow)")
        if isinstance(self.solver, FiniteVolumeSolver):
            self.solver.evolve(nt=nt, dt=dt, tol=self._tol, source_rate=source_rate,
                               base_level=self.base_level,
                               water_level=self._water_level_in_time(),
                               step_control=self.step_control)
            return
        dyn = None
        if self._gravel_attrition is not None:
            from fluvtree.common.gravel_attrition import dynamic_source
            dyn = dynamic_source(self.network, self.closure, self._gravel_attrition,
                                 intermittency=self.solver.intermittency,
                                 sinuosity=self.solver.sinuosity)
        self.solver.evolve(nt=nt, dt=dt, niter=self._niter, tol=self._tol,
                           source_rate=source_rate, dynamic_source=dyn)


class GravelBed(DiffusionProcess):
    """Gravel-bed long-profile process (noncohesive banks, no form drag).

    Thin preset over :class:`DiffusionProcess` with a :class:`GravelClosure`. Grain
    size ``D`` is needed for a river confined by its valley (the default); with
    ``valley_confined=False`` it is optional (it only resolves width and depth).
    ``gravel_attrition`` (fractional load loss per km) turns on Sternberg fining;
    ``uplift`` (rate, +up / -subsidence) turns on tectonic forcing. ``rock_K``,
    ``rock_m``, ``rock_discharge`` and ``floor_scale`` put erodible (or, with
    ``rock_K = 0``, fixed) rock under the alluvium, and ``base_level`` moves base
    level in time, and ``step_control`` lets a step be covered in shorter ones;
    see :class:`DiffusionProcess`."""

    def __init__(self, network=None, D=None, tol=None, niter=None,
                 gravel_attrition=None, uplift=None, source_sink=None,
                 valley_confined=True, backwater=False, water_level=None,
                 hydraulic_radius=None, floodplain=False,
                 floodplain_manning_n=None, floodplain_interaction=None,
                 rock_K=None, rock_m=0.5, rock_discharge="Q", floor_scale=None,
                 base_level=None, step_control=True, **closure_kwargs):
        if hydraulic_radius is None:
            hydraulic_radius = bool(valley_confined) and (not backwater or floodplain)
        super().__init__(network, GravelClosure(D=D, hydraulic_radius=hydraulic_radius,
                                                **closure_kwargs),
                         tol=tol, niter=niter, gravel_attrition=gravel_attrition,
                         uplift=uplift, source_sink=source_sink,
                         valley_confined=valley_confined, backwater=backwater,
                         water_level=water_level, floodplain=floodplain,
                         floodplain_manning_n=floodplain_manning_n,
                         floodplain_interaction=floodplain_interaction,
                         rock_K=rock_K, rock_m=rock_m, rock_discharge=rock_discharge,
                         floor_scale=floor_scale, base_level=base_level,
                         step_control=step_control)


class SandBed(DiffusionProcess):
    """Sand-bed long-profile process (cohesive mud banks + form drag).

    Thin preset over :class:`DiffusionProcess` with a :class:`SandClosure`. Requires
    grain size ``D``, Manning's ``n``, and the critical bank stress
    ``tau_crit_bank``. Use a sloped initial ``z`` (sand is singular at ``S=0``).
    ``uplift`` (rate, +up / -subsidence) turns on tectonic forcing.
    ``width_mode`` ("valley" or "capped") lets the flow fill the valley ``B``
    wall to wall, always or once the self-formed width reaches the walls, under
    normal flow or ``backwater``.
    ``rock_K``, ``rock_m``, ``rock_discharge`` and ``floor_scale`` put erodible
    (or, with ``rock_K = 0``, fixed) rock under the alluvium, and ``base_level``
    moves base level in time, and ``step_control`` lets a step be covered in
    shorter ones; see :class:`DiffusionProcess`."""

    def __init__(self, network=None, D=None, n=None, tau_crit_bank=None,
                 tol=None, niter=None, uplift=None, source_sink=None,
                 valley_confined=True, backwater=False, water_level=None,
                 hydraulic_radius=None, floodplain=False,
                 floodplain_manning_n=None, floodplain_interaction=None,
                 width_mode=None, rock_K=None, rock_m=0.5, rock_discharge="Q",
                 floor_scale=None, base_level=None, step_control=True,
                 **closure_kwargs):
        if hydraulic_radius is None:
            # the width modes were built and tested on the depth (wide channel)
            hydraulic_radius = (bool(valley_confined) and (not backwater or floodplain)
                                and width_mode is None)
        super().__init__(
            network,
            SandClosure(D=D, n=n, tau_crit_bank=tau_crit_bank,
                        hydraulic_radius=hydraulic_radius, **closure_kwargs),
            tol=tol, niter=niter, uplift=uplift, source_sink=source_sink,
            valley_confined=valley_confined, backwater=backwater,
            water_level=water_level, floodplain=floodplain,
            floodplain_manning_n=floodplain_manning_n,
            floodplain_interaction=floodplain_interaction,
            width_mode=width_mode, rock_K=rock_K, rock_m=rock_m,
            rock_discharge=rock_discharge, floor_scale=floor_scale,
            base_level=base_level, step_control=step_control)
