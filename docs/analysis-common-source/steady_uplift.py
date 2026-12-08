"""
A steady state under uniform uplift: the evolving channel, supplied at its
head with the equilibrium load of its initial slope, under uplift U through
the process argument. At a steady state the stored bed material does not
change, so what leaves at the outlet is what the head supplies plus what the
uplift brings, U (1 - lambda_p) times the valley area (sum of B L over the
cells). Printed: the relative imbalance of that identity, and the slope
change, as the run goes.

Run from the worktree root:
    PYTHONPATH=src:tests python docs/analysis-common-source/steady_uplift.py
"""

import warnings

import numpy as np

import fluvtree as ft
from test_evolving_channel import GRAVEL, YR, _net

U = 1e-3 / YR
net = _net(1.0, x=np.linspace(0.0, 100e3, 26))
p = ft.EvolvingChannel(net, closure=GRAVEL, Xi=1.0, k_w=1e-2, uplift=U)
s = p.solver
area = float(np.sum(s._Bn * s._Lcell))
brought = U * (1.0 - s.lambda_p) * area
supplied = s.boundary_fluxes()[0]
z0 = s.z_f.copy()
print("supply %.6e m3/s, uplift brings %.6e m3/s, valley area %.6e m2" % (supplied, brought, area))
t = 0.0
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for dt_yr, n in ((100, 10), (1000, 10), (10000, 10), (1e5, 10)):
        for _ in range(n):
            p.step(dt_yr * YR)
            t += dt_yr
        sup, out = s.boundary_fluxes()
        S = (s.z_f[0] - s.z_f[-1]) / (s.x[0][-1] - s.x[0][0])
        print("t %9.0f yr: outflow %.9e, supply + uplift %.9e, relative imbalance %.3e, "
              "mean slope %.6f, substeps %d"
              % (t, out, sup + s.source_volume_rate(), (out - sup - s.source_volume_rate())
                 / (sup + s.source_volume_rate()), S, s.last_substeps))
print("source_volume_rate %.9e against U (1 - lambda_p) area %.9e" % (s.source_volume_rate(), brought))
