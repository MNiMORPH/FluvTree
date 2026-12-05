"""
Trial for A5, not in the solver: the floor's offset anchored at the bank
height. The floored energy E - D(h) has slope max(n, mu) for any D that
differs from the solver's by a constant per node; the solver's D is zero
above every range of n < mu. Here it is D(h) - D(H), zero at the bank height
H (where H lies in the scan's grid; else the solver's D): flow in bank
between the two ranges then has E untouched, and a bankfull node's E - D no
longer moves with H through the range above the banks; flow over the banks
above the upper range carries the offset instead. The outlet's level is
lowered by the same anchored D (`_boundary` calls `_floor_drop`).
``install(s)`` wraps the solver's `_floor_drop` on one instance.
"""
import types
import numpy as np


def install(s):
    drop = s._floor_drop

    def anchored(h, E, Hp, b, mu):
        D, under = drop(h, E, Hp, b, mu)
        n = s._n
        Ha = np.broadcast_to(Hp, (n,)).astype(float)
        on = Ha > 0
        if np.any(on):
            Hh = np.where(on, Ha, 1.0)
            DH = drop(Hh, s._floor_raw(Hh, Hp, b)[0], Hp, b, mu)[0]
            D = D - np.where(on, DH, 0.0)
        return D, under
    s._floor_drop = anchored


# As a pytest plugin (``-p anchor``), for every solver of a test run: the
# class's `_floor_drop` anchored at the bank height.
def _class_install():
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as S
    drop = S._floor_drop

    def anchored(self, h, E, Hp, b, mu):
        D, under = drop(self, h, E, Hp, b, mu)
        Ha = np.broadcast_to(Hp, (self._n,)).astype(float)
        on = Ha > 0
        if np.any(on):
            Hh = np.where(on, Ha, 1.0)
            DH = drop(self, Hh, self._floor_raw(Hh, Hp, b)[0], Hp, b, mu)[0]
            D = D - np.where(on, DH, 0.0)
        return D, under
    S._floor_drop = anchored


def pytest_configure(config):
    _class_install()


def pytest_report_header(config):
    return "anchor plugin: the floor's offset anchored at the bank height"
