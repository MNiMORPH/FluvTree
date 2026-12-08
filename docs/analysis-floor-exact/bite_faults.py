"""
Faults for bite.py, loaded as a pytest plugin (-p bite_faults) with FAULT naming one:
  depth_length   the divided channel's fitted length back to h / (kappa S) (_fit_length = "depth")
  psi_above      above critical flow the old length's psi (X = h where Fr_c >= 1) in place of psi = 1
  anchor_low     the anchor below the lowest range at its own depth (_floor_anchor_low = False)
  coarse_scan    the floor's scan without the 40 depths between 1 and 1.1 critical depths
  no_kink        the floor's quadratures not split at the corner (_floor_kink returns None)
  part_old_rho   the floor per part's psi from h / (kappa L S) whatever _fit_length says
"""
import os
import numpy as np
import fluvtree.solvers.evolving_channel as ec
E = ec.EvolvingChannelSolver
fault = os.environ.get("FAULT")

if fault == "depth_length":
    E._fit_length = "depth"
elif fault == "psi_above":
    _orig = E._fit_ratio

    def _ratio(self, h, Hp, b, Q, B):
        f, df = _orig(self, h, Hp, b, Q, B)
        h = np.asarray(h, float)
        g = self._geometry_two(h, Hp, b, B)
        Kt = g["K_c"] + g["K_f"]
        on = (np.asarray(Q) > 0) & (Kt > 0) & (h > 0)
        Qc = np.where(on, Q * g["K_c"] / np.where(on, Kt, 1.0), 0.0)
        sup = on & (Qc * Qc / (self.g * b * b * np.where(on, h, 1.0) ** 3) >= 1.0)
        return np.where(sup, 1.0, f), np.where(sup, 0.0, df)
    E._fit_ratio = _ratio
elif fault == "anchor_low":
    _init = E.__init__

    def __init__(self, *a, **k):
        _init(self, *a, **k)
        self._floor_anchor_low = False
    E.__init__ = __init__
elif fault == "coarse_scan":
    E._floor_scan = lambda self: np.logspace(np.log10(0.05), np.log10(20.0), 241)
elif fault == "no_kink":
    E._floor_kink = lambda self, *a: None
elif fault == "part_old_rho":
    _fd = E._fit_depth
    _cc = E._floor_c_channel

    def _c(self, hh, Hp, b, B, Q, L, fitted=True):
        keep = self._fit_length
        self._fit_length = "depth"
        try:
            return _cc(self, hh, Hp, b, B, Q, L, fitted)
        finally:
            self._fit_length = keep
    E._floor_c_channel = _c
