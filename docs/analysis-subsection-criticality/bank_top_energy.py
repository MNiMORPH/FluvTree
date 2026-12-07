"""
The specific energy just over the banks, four ways, at the Beaver Creek junction node (the creek's
last node of docs/analysis-whitewater-junctions/ybw_flow_diag.py, graded up: b 15.0 m, bank height
0.427 m, valley 500 m, Q 5.93 m3/s; the solver's own section functions at its parameters).
  E_alpha   h + alpha u^2 / 2g, u = Q / A, alpha the divided section's coefficient (the solver's form):
            the velocity head weighted by energy flux, sum_i Q_i u_i^2 / (2 g Q), Q_i by conveyance
  E_mean    h + (Q / A)^2 / 2g (the whole section's mean velocity; its dE/dh = 1 - Q^2 T / g A^3)
  E_chan    h + u_c^2 / 2g, u_c = Q_c / A_c (the channel's own flow, Q_c by conveyance)
  frozen    dE/dh with each part's discharge held: 1 - sum_i (Q_i / Q) Fr_i^2,
            Fr_i^2 = u_i^2 T_i / (g A_i) (criticality by subsection, energy-flux weighted)
Printed: y = h - H, the floodplain's share of the discharge, Fr of the channel and of the
floodplain, and dE/dh of each form (central differences of 1e-6 m).
Run: PYTHONPATH=../../src python bank_top_energy.py
"""
import sys, warnings
import numpy as np
sys.path.insert(0, "../analysis-whitewater-junctions")
warnings.simplefilter("ignore")
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)
x = np.arange(5) * 100.0
net = build_network([[]], [[]], x=[x], z=[0.00238 * (500 - x)], Q=[np.full(5, 5.93)], B=[np.full(5, 500.0)],
                    S0=0.00238, x_bl=500.0, z_bl=0.0, water_surface_bl="normal")
s = E(net, CL, Xi=0.00404, k_w=3.1491e-7, k_n=1e-3, intermittency=0.0502)
b, H, Q, B, g = 15.0, 0.427, 5.93, 500.0, s.g
print(__doc__)


def parts(h):
    W, y, Ac, Rc, Kc, Af, Rf, Kf = s._flow(np.atleast_1d(h), np.array([H]), np.array([b]), np.array([Q]), np.array([B]))
    Kc, Kf, Ac, Af, y = Kc[0], Kf[0], Ac[0], Af[0], y[0]
    Qc, Qf = Q * Kc / (Kc + Kf), Q * Kf / (Kc + Kf)
    return Ac, Af, Qc, Qf, y, W[0]


def E_alpha(h):
    Ac, Af, Qc, Qf, y, W = parts(h)
    return h + (Qc * (Qc / Ac) ** 2 + (Qf * (Qf / Af) ** 2 if Af > 0 else 0.0)) / (2 * g * Q)


def E_mean(h):
    Ac, Af, Qc, Qf, y, W = parts(h)
    return h + (Q / (Ac + Af)) ** 2 / (2 * g)


def E_chan(h):
    Ac, Af, Qc, Qf, y, W = parts(h)
    return h + (Qc / Ac) ** 2 / (2 * g)


def frozen(h):
    Ac, Af, Qc, Qf, y, W = parts(h)
    Frc2 = (Qc / Ac) ** 2 * b / (g * Ac)
    Frf2 = (Qf / Af) ** 2 * W / (g * Af) if Af > 0 else 0.0
    return 1 - (Qc * Frc2 + Qf * Frf2) / Q, Frc2 ** 0.5, Frf2 ** 0.5, Qf / Q


d = lambda f, h: (f(h + 1e-6) - f(h - 1e-6)) / 2e-6
print("%8s %8s %7s %7s | %8s %8s %8s %8s" % ("y [m]", "Qf / Q", "Fr_c", "Fr_f", "alpha", "mean", "chan", "frozen"))
for y in (-0.05, -0.01, 0.0005, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4):
    h = H + y
    fz, frc, frf, sh = frozen(h)
    print("%8.4f %8.4f %7.3f %7.3f | %8.3f %8.3f %8.3f %8.3f" % (y, sh, frc, frf, d(E_alpha, h), d(E_mean, h), d(E_chan, h), fz))
