"""Sediment volume in, out and stored on the Beaver-scale reach of two_evolve.py
(relief s, floor on), steps of DT yr, each checked to be one part (backward Euler:
the fluxes of the end state times the step). Two storages:
  M = stored_volume(): (1 - lam) L (b z_t + (B - b) z_f), z_f the bank top
  V = M + (1 - lam) L (B - b) s: the ground's mean, s above the bank top
usage: mass.py S NSTEPS DT_YR"""
import sys, warnings
sys.path.insert(0, "src"); sys.path.insert(0, "tests")
import numpy as np
from test_two_flow import *
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.sand import SandClosure
rel, nst, dty = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
YR = 3.15576e7
x = np.arange(10) * 100.0
net = build_network([[]], [[]], x=[x], z=[0.00238 * (1000.0 - x)], Q=[np.full(10, Q_BEAVER)],
                    B=[np.full(10, B_VAL)], S0=0.00238, x_bl=1000.0, z_bl=0.0,
                    water_surface_bl="normal", Q_s_0=1e-4)
warnings.simplefilter("ignore")
s = EvolvingChannelSolver(net, SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0), Xi=0.00404,
                          k_w=3.1491e-7, k_n=1e-3, intermittency=0.0502, flow_parts="divided",
                          floodplain_relief=rel, relief_floor=True, max_parts=5)
lam, L, B = s.lambda_p, s._Lcell, s._Bn
relief = lambda: float(np.sum((1 - lam) * L * (B - s.b) * rel))
M0, V0, b0 = s.stored_volume(), s.stored_volume() + relief(), s.b.copy()
budget = 0.0
for k in range(nst):
    s.evolve(1, dty * YR)
    assert s.last_substeps == 1, s.last_substeps
    qin, qout = s.boundary_fluxes()
    budget += dty * YR * (qin - qout + s.source_volume_rate())
dM, dV = s.stored_volume() - M0, s.stored_volume() + relief() - V0
print("s %g, %d steps of %g yr: in - out %.6e m3; dM %.6e (dM - budget %.3e); "
      "dV %.6e (dV - budget %.3e); sum L (b - b0) %.6e m2; b %.4f..%.4f -> %.4f..%.4f m"
      % (rel, nst, dty, budget, dM, dM - budget, dV, dV - budget,
         float(np.sum(L * (s.b - b0))), b0.min(), b0.max(), s.b.min(), s.b.max()))
