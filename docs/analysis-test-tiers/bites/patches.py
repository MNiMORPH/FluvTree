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
