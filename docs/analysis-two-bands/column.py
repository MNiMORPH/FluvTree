"""
One node, depth by depth: raw n, floored n, the raw specific energy E, the
solver's floored E, and E_mu (the line of _floor_depth continued to that depth).
Usage: PYTHONPATH=src:tests python docs/analysis-two-bands/column.py CASE DX B_TARGET [MU]
Picks the node of CASE on nodes DX apart whose valley width is nearest B_TARGET;
a negative B_TARGET -k picks node k.

Columns:
  h        depth [m]
  n_raw    dE/dh + (psi - 1/2) L s with all of the velocity head, floor off
  n_floor  the same with the solver's E (option `_energy_floor = mu`), central
           difference 1e-6 h (meaningless within 1e-6 h of the kink of min(E, E_mu))
  E_raw    specific energy, floor off [m]
  E_floor  the solver's E with the floor [m]
  E_mu     E(h*) - mu (h* - h) + integral of (psi - 1/2) L s from h to h* (16-point
           Gauss, as the solver) [m]; blank above h*
  used     which of E_raw, E_mu the solver takes (min below h*)
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T
from fluvtree.solvers.evolving_channel import _GAUSS_16

name, dx, Bt = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
MU = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
print(__doc__)
s, x = C.solver(C.CASES[name], dx)
s._friction_fit = 10.0 / 3.0
j = int(np.argmin(np.abs(s._Bn - Bt))) if Bt >= 0 else int(-Bt)
H = s.z_f - s.z_t
Hp = np.maximum(H, 0.0)
print("case %s dx %g node %d x %.0f m: H %.4f b %.2f B %.2f Q %.2f L %.1f mu %g fit 10/3"
      % (name, dx, j, x[j], Hp[j], s.b[j], s._Bn[j], s._Qn[j], s._Ldown[j], MU))
hs, Es = s._floor_depth(Hp, s.b, MU)
print("h* %.5f  E(h*) %.5f" % (hs[j], Es[j]))
hg = np.linspace(0.15, 0.75, 121) * (s._Qn[j] / s.b[j] / 0.6863) ** (2 / 3.0) if len(sys.argv) <= 5 else \
    np.linspace(float(sys.argv[5]), float(sys.argv[6]), 121)
print("%8s %8s %8s %9s %9s %9s %s" % ("h", "n_raw", "n_floor", "E_raw", "E_floor", "E_mu", "used"))
for h in hg:
    hv = s.h.copy(); hv[:] = h
    s._energy_floor = None
    nr = T.raw_n(s, hv, Hp)[j]; Er = T.section_E(s, hv, H)[j]
    s._energy_floor = MU
    nf = T.floored_n(s, hv, H)[j]; Ef = T.section_E(s, hv, H)[j]
    if h < hs[j]:
        span = hs[j] - h
        xg, wg = _GAUSS_16
        integ = sum(0.5 * w * s._floor_parts(hv * 0 + h + span * 0.5 * (xq + 1.0), Hp, s.b)[1][j]
                    for xq, w in zip(xg, wg)) * span
        Em = Es[j] - MU * span + integ
        used = "E_mu" if Em < Er else "E_raw"
        print("%8.4f %8.4f %8.4f %9.5f %9.5f %9.5f %s" % (h, nr, nf, Er, Ef, Em, used))
    else:
        print("%8.4f %8.4f %8.4f %9.5f %9.5f %9s %s" % (h, nr, nf, Er, Ef, "", "above h*"))
