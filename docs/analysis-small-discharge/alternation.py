"""
Is the node-to-node alternation of the depth at small discharge the odd-even
mode of the standard step? Network of parts_table.py: two steps of 20 yr with
every discharge as built, then tributary 1 at f times its discharge (the trunk
carrying the sum). The bed is held; the flow alone is solved
(``solve_flow(stability_floor=None, friction_fit=..., store=False)``, tol 1e-9 m,
max_iter 400) from h (Q_new / Q_old)^(3/5), with friction_fit None (the mean
of the two friction slopes, psi = 1/2: the default of ``evolve``) and 10/3
(the fitted weight).

docs/note-stability-limit: a departure passed from the lower to the upper node
of a reach is multiplied by A = (e - (1 - psi) r) / (e + psi r), e = dE/dh
(1 - Fr^2), r = L s, s = -dS/dh (= (10/3) S / h, Manning, wide). With psi = 1/2
and r >> 1, A -> -1: an odd-even mode passed up the reach undamped. Then the
energy equation fixes, to first order, only the sum S_u + S_d of the two
friction slopes of a reach (to L (S_u + S_d) / 2 = bed drop), not each.

Printed per f and weight, along tributary 1 (index 0 at the head, 19 at the
junction):
  h/h_n          depth over the normal depth of a wide channel at the new
                 discharge on the floodplain slope to the node below
  (S_i+S_i+1)/2S_b  mean friction slope of each reach over its bed slope
  r              (10/3) L S_f / h at each node
  A pred         A at psi = 1/2 or psi(r), from e = 1 - Fr^2 and r of the node
  A meas         departure ratio d_i / d_(i+1) of the alternating part,
                 d_i = h_i - (h_(i-1) + h_(i+1)) / 2 over h (interior nodes)
  amp            largest |d_i| / h_i over the interior of the tributary

    PYTHONPATH=<src>:. python alternation.py
"""
import warnings

import numpy as np

import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

warnings.simplefilter("ignore")
np.set_printoptions(linewidth=120)
print(__doc__)
for form in ("plain", "scaled"):
    for f in (1.0, 1e-3, 1e-6, 1e-9):
        for fit in (None, 10.0 / 3.0):
            net = Z.network()
            s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form)
            s.evolve(2, Z.DT)
            Q_old = s._Qn.copy()
            Z.set_trib(net, f)
            s._take_state()
            s.h = s.h * (s._Qn / Q_old) ** 0.6
            try:
                out = s.solve_flow(tol=1e-9, max_iter=400, stability_floor=None,
                                   friction_fit=fit, store=False)
            except RuntimeError as e:
                print("form %s f %g fit %s: %s" % (form, f, fit, e))
                continue
            trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
            h, Sf, Fr = out["h"][trib], out["friction_slope"][trib], out["froude"][trib]
            zt = s.z_t[trib]
            L = s._Ldown[trib]
            zf = s.z_f
            z_d = np.where(s._down < 0, s.z_bl, zf[np.maximum(s._down, 0)])
            S_ref = np.maximum((zf - z_d) / s._Ldown, 1e-9)
            hn = ((s._Qn / (s._K * s.b * np.sqrt(S_ref))) ** 0.6)[trib]
            Sb = (zt[:-1] - zt[1:]) / L[:-1]
            r = (10.0 / 3.0) * L * Sf / h
            e = 1.0 - Fr ** 2
            psi = 0.5 if fit is None else 1.0 / (1.0 - np.exp(-r)) - 1.0 / r
            A = (e - (1.0 - psi) * r) / (e + psi * r)
            d = (h[1:-1] - 0.5 * (h[:-2] + h[2:])) / h[1:-1]
            print("form %s, f = %g, friction_fit %s" % (form, f, fit))
            print("  h/h_n:", np.array2string(h / hn, precision=4))
            print("  (S_i+S_i+1)/2S_b:", np.array2string(0.5 * (Sf[:-1] + Sf[1:]) / Sb, precision=4))
            print("  r: %.3g to %.3g; A pred: %.6f to %.6f" % (r.min(), r.max(), np.min(A), np.max(A)))
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = d[:-1] / d[1:]
            print("  A meas (interior):", np.array2string(ratio, precision=4))
            print("  amp %.4e" % np.max(np.abs(d)))
