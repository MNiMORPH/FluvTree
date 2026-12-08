"""Patches shared by the modules of bites: each applies itself and returns its undo."""

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as S


def wrap(cls, name, make):
    """Replace ``cls.name`` by ``make(original)``; return the undo."""
    original = cls.__dict__[name]

    def undo():
        setattr(cls, name, original)
    setattr(cls, name, make(original))
    return undo


def width_off(factor):
    """The width equation's root times ``factor`` at every trial state."""
    return lambda: wrap(S, "_width", lambda f: lambda self, *a, **k: factor * f(self, *a, **k))


def face_load_off(factor, key="Qc"):
    """The channel's load across every face times ``factor``."""
    def make(f):
        def faces(self, *a, **k):
            sf, dF = f(self, *a, **k)
            sf = dict(sf)
            sf[key] = factor * sf[key]
            return sf, dF
        return faces
    return lambda: wrap(S, "_faces", make)


def width_change_off(factor):
    """The change of width over each trial step, b - b_old, times ``factor``."""
    def make(f):
        def width(self, h, H, b, b_old, dt):
            return b_old + factor * (f(self, h, H, b, b_old, dt) - b_old)
        return width
    return lambda: wrap(S, "_width", make)


def arriving_off(factor, key="Q_in"):
    """What arrives at every cell from the faces above it times ``factor``."""
    def make(f):
        def arriving(self, *a, **k):
            out = dict(f(self, *a, **k))
            out[key] = factor * out[key]
            return out
        return arriving
    return lambda: wrap(S, "_arriving", make)


def faces_see_closed_cells():
    """The faces built as if no cell were without a channel, so that the width a
    closed cell carries as a label is seen there."""
    def make(f):
        def faces(self, *a, **k):
            held = self._closed_fixed
            self._closed_fixed = None
            try:
                return f(self, *a, **k)
            finally:
                self._closed_fixed = held
        return faces
    return lambda: wrap(S, "_faces", make)


def junction_face_load_off(factor):
    """The channel's load across the face below the last node of every segment
    that flows into another (a junction) times ``factor``; other faces as they are."""
    import numpy as np

    def make(f):
        def faces(self, *a, **k):
            sf, dF = f(self, *a, **k)
            ends = np.asarray(self._starts) + np.asarray(self._lengths) - 1
            ends = ends[self._down[ends] >= 0]
            sf = dict(sf)
            q = sf["Qc"].copy()
            q[ends] = factor * q[ends]
            sf["Qc"] = q
            return sf, dF
        return faces
    return lambda: wrap(S, "_faces", make)


def widening_where(rate, which):
    """``rate`` [m/s] added to the rate of change of the width at the nodes whose
    discharge ``which(Q)`` picks (the section's own nodes only)."""
    import numpy as np

    def make(f):
        def section(self, h, H, b, Q=None, B=None, *a, **k):
            out = f(self, h, H, b, Q, B, *a, **k)
            q = self._Qn if Q is None else np.asarray(Q)
            if np.shape(out.get("dbdt")) == np.shape(q) == (self._n,):
                out = dict(out)
                out["dbdt"] = out["dbdt"] + np.where(which(q), rate, 0.0)
            return out
        return section
    return lambda: wrap(S, "_section", make)


def hidden_depth_memory(factor):
    """A solver that keeps something of its own that the network does not carry:
    from its second step on, its depth at the start of a step times ``factor``."""
    def make(f):
        def take_state(self, *a, **k):
            out = f(self, *a, **k)
            if getattr(self, "_bite_stepped", False):
                self.h = factor * self.h
            self._bite_stepped = True
            return out
        return take_state
    return lambda: wrap(S, "_take_state", make)


def scaled_friction_off(factor):
    """The scaled form's friction slope times ``factor`` (the plain form as it is)."""
    def make(f):
        def hydraulics(self, *a, **k):
            out = dict(f(self, *a, **k))
            out["S"] = factor * out["S"]
            return out
        return hydraulics
    return lambda: wrap(S, "_hydraulics_scaled", make)


def plain_friction_off(factor):
    """The plain form's friction slope times ``factor``."""
    def make(f):
        def hydraulics(self, *a, **k):
            out = dict(f(self, *a, **k))
            out["S"] = factor * out["S"]
            return out
        return hydraulics
    return lambda: wrap(S, "_hydraulics_plain", make)


def width_asks_the_closure():
    """The width equation asks the closure for its equilibrium width at every trial state."""
    def make(f):
        def width(self, *a, **k):
            self.closure.channel_width(float(self._Qn[0]), 1e-3)
            return f(self, *a, **k)
        return width
    return lambda: wrap(S, "_width", make)


def energy_floor_off():
    """The section built as if no energy floor were set (``_energy_floor`` None)."""
    def make(f):
        def section(self, *a, **k):
            held = self._energy_floor
            self._energy_floor = None
            try:
                return f(self, *a, **k)
            finally:
                self._energy_floor = held
        return section
    return lambda: wrap(S, "_section", make)
