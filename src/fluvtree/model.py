"""
The FluvTree model: holds a river and the ordered ruleset that evolves it.

*FluvTree holds what is; its methods modify what is.* A :class:`FluvTree` wraps a
:class:`~fluvtree.network.RiverNetwork` -- the structure and its variables -- and
owns the **processes** that modify those variables, together with the scheduler
that runs them and the clock. It is the single object a user instantiates, attaches
physics to, and runs::

    import fluvtree as ft
    net   = ft.RiverNetwork.from_segment_lists(up, down)   # the structure + state
    model = ft.FluvTree(net)                               # the model
    model.add(ft.GravelBed(D=0.05))                        # attach physics
    model.run(until=3.0e12, dt=3.0e10)                     # run it
    model.save("run.ckpt")                                 # checkpoint it
    model = ft.FluvTree.load("run.ckpt")                   # and run on, bit for bit

The :class:`~fluvtree.scheduler.Scheduler` is the machinery inside :meth:`run`; use
it directly for advanced ordered-ruleset control. Processes attached here are bound
to this model's network automatically (see :class:`~fluvtree.processes.base.Process`).
"""

from fluvtree.scheduler import Scheduler

#: the tag and version of the checkpoint files of :meth:`FluvTree.save`
CHECKPOINT_FORMAT = "FluvTree checkpoint"
CHECKPOINT_VERSION = 1


def _package_version():
    """FluvTree's installed version, or None where it is run from source."""
    try:
        from importlib.metadata import version
        return version("fluvtree")
    except Exception:
        return None


def read_checkpoint(path):
    """The model and the ``extra`` dict saved in the checkpoint ``path`` by
    :meth:`FluvTree.save`, as ``(model, extra)``. Load only checkpoints you
    trust: unpickling runs code."""
    import pickle
    with open(path, "rb") as f:
        payload = pickle.load(f)
    if not (isinstance(payload, dict)
            and payload.get("format") == CHECKPOINT_FORMAT):
        raise ValueError("%s is not a FluvTree checkpoint" % path)
    if payload["version"] != CHECKPOINT_VERSION:
        raise ValueError("%s is a FluvTree checkpoint of version %r; this "
                         "FluvTree reads version %r"
                         % (path, payload["version"], CHECKPOINT_VERSION))
    return payload["model"], payload.get("extra", {})


def _unpicklable(model):
    """The attributes of the model's processes and solvers that cannot be
    pickled, as text (``processes[0].base_level``), for the error message."""
    import pickle
    found = []
    for k, process in enumerate(model.processes):
        owners = [("processes[%d]" % k, process)]
        solver = getattr(process, "solver", None)
        if solver is not None:
            owners.append(("processes[%d].solver" % k, solver))
        for label, obj in owners:
            for name, value in vars(obj).items():
                if name in ("network", "solver"):
                    continue
                try:
                    pickle.dumps(value)
                except Exception:
                    found.append("%s.%s" % (label, name))
    return ", ".join(found) if found else "an attribute of the model"


class FluvTree(object):
    """
    A river-network model: a :class:`RiverNetwork` plus its ordered ruleset.

    Parameters
    ----------
    network : RiverNetwork
        The canonical structure and state the model evolves.
    processes : iterable, optional
        An initial ordered ruleset; each is attached (and bound) as by :meth:`add`.
        More can be added later.
    """

    def __init__(self, network, processes=None):
        self.network = network
        self._scheduler = Scheduler(network)
        if processes is not None:
            for p in processes:
                self.add(p)

    # ------------------------------------------------------------------ #
    # State
    # ------------------------------------------------------------------ #

    @property
    def processes(self):
        """The ordered ruleset (list of bound processes), in run order."""
        return self._scheduler.processes

    @property
    def t(self):
        """Canonical model time [s] -- it lives on the graph, so it *is* state."""
        return float(self.network.graph.graph.get("t", 0.0))

    # ------------------------------------------------------------------ #
    # Building the ruleset
    # ------------------------------------------------------------------ #

    def add(self, process):
        """
        Attach a process to the ruleset, after those already added.

        If the process is unbound (constructed with just its physics, e.g.
        ``ft.GravelBed(D=0.05)``), it is bound to this model's network here. Returns
        ``self`` so attachments chain: ``model.add(a).add(b)``.
        """
        self._scheduler.add(process)
        return self

    # ------------------------------------------------------------------ #
    # Running
    # ------------------------------------------------------------------ #

    def restart_history(self):
        """Drop every process's time history before the next step: call it
        where a forcing jumps rather than changes smoothly (see
        :meth:`fluvtree.processes.base.Process.restart_history`)."""
        for p in self.processes:
            p.restart_history()

    def run(self, dt, nt=None, until=None):
        """
        Advance the model, running the whole ruleset each step.

        Give exactly one of:

        - ``nt`` -- take ``nt`` steps of size ``dt``;
        - ``until`` -- step by ``dt`` until the canonical time reaches ``until``
          (the final step is shortened so time lands exactly on the target).

        Returns the new canonical time :attr:`t`.
        """
        if (nt is None) == (until is None):
            raise ValueError("give exactly one of nt or until")
        if nt is not None:
            self._scheduler.run(int(nt), dt)
        else:
            target = float(until)
            eps = 1.0e-9 * max(abs(target), 1.0)
            while self.t < target - eps:
                self._scheduler.step(min(dt, target - self.t))
        return self.t

    # ------------------------------------------------------------------ #
    # Checkpoint and restart
    # ------------------------------------------------------------------ #

    def save(self, path, extra=None):
        """
        Save the whole model to the file ``path``: a checkpoint from which
        :meth:`load` restarts the run where it stopped, bit for bit.

        The model is pickled whole: the network (topology, every field, the
        clock ``t``), the processes in run order with their parameters, and
        their solvers with every private attribute -- the BDF2 history (the bed
        of the step before last and that step's length), what the history was
        taken under, the step control's next substep and the rock last
        written. A run of ``2 N`` steps and a run of ``N`` steps, saved,
        loaded and run ``N`` more give the same numbers.

        The file is written beside ``path`` and moved onto it when complete, so
        a run stopped while saving leaves the previous checkpoint whole. A
        process attribute that cannot be pickled (a ``lambda`` or a function
        defined inside another, such as ``base_level=lambda t: ...``) is named
        in the error; a function defined at the top level of a module pickles
        by name, and that module must be importable where the checkpoint is
        loaded. Load only checkpoints you trust: unpickling runs code.

        ``extra``: an optional dict saved beside the model, for a driver's own
        settings (the BMI keeps its time step there); :func:`read_checkpoint`
        returns it.
        """
        import os
        import pickle
        payload = {"format": CHECKPOINT_FORMAT, "version": CHECKPOINT_VERSION,
                   "fluvtree": _package_version(), "model": self,
                   "extra": dict(extra or {})}
        try:
            data = pickle.dumps(payload, protocol=pickle.HIGHEST_PROTOCOL)
        except Exception as err:
            raise TypeError("the model cannot be saved: %s (%s). Give such an "
                            "attribute as a value, or as a function defined at "
                            "the top level of a module."
                            % (_unpicklable(self), err)) from None
        tmp = "%s.part" % path
        with open(tmp, "wb") as f:
            f.write(data)
        os.replace(tmp, path)

    @classmethod
    def load(cls, path):
        """The model saved in the checkpoint ``path`` by :meth:`save`, ready to
        run on from the time at which it was saved. Load only checkpoints you
        trust: unpickling runs code."""
        return read_checkpoint(path)[0]

    # ------------------------------------------------------------------ #
    # Views
    # ------------------------------------------------------------------ #

    def plot(self, ax=None, **kwargs):
        """
        Plot the current long profile (elevation vs downstream distance).

        Delegates to :func:`fluvtree.plot.long_profile`, imported lazily so bare
        ``import fluvtree`` pulls in no matplotlib. Returns the matplotlib ``Axes``.
        """
        from fluvtree.plot import long_profile
        return long_profile(self.network, ax=ax, **kwargs)

    def plot_slope_area(self, against="Q", ax=None, **kwargs):
        """The log-log slope diagnostic (slope vs discharge by default). Delegates
        to :func:`fluvtree.plot.slope_area`."""
        from fluvtree.plot import slope_area
        return slope_area(self.network, against=against, ax=ax, **kwargs)

    def plot_planform(self, ax=None, **kwargs):
        """A schematic map of the network. Delegates to
        :func:`fluvtree.plot.planform`."""
        from fluvtree.plot import planform
        return planform(self.network, ax=ax, **kwargs)
