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
