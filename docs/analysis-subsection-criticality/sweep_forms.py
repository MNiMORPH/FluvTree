"""
Least dE/dh just over the banks (y from 1e-5 to 2 bank heights, 400 points, log-spaced), for the
velocity-head forms of bank_top_energy.py, over valley width / channel width B / b, the channel's
Froude number at bankfull Fr_bf, plain and Debord, and a floodplain twice as rough (n_f / n_c = 2).
Channel b = 15 m, bank height H = 0.427 m (the Beaver node); Q set so that the channel's Froude
number at bankfull is Fr_bf; the friction slope does not enter the split of the discharge.
Run: PYTHONPATH=../../src python sweep_forms.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

b, H, g = 15.0, 0.427, 9.81
x = np.arange(5) * 100.0
print(__doc__)
print("%-14s %6s %6s | %8s %8s %8s | %s" % ("form", "B/b", "Fr_bf", "alpha", "chan", "frozen", "y at least alpha [m]"))
for label, kw, nratio in (("plain", {}, 1.0), ("debord", dict(floodplain_interaction="debord"), 1.0),
                          ("rough fp x2", {}, 2.0)):
    for Bb in (2, 5, 33.3, 100, 300):
        B = b * Bb
        for Fr in (0.3, 0.6, 0.9):
            Q = Fr * np.sqrt(g * H) * b * H
            net = build_network([[]], [[]], x=[x], z=[0.002 * (500 - x)], Q=[np.full(5, Q)], B=[np.full(5, B)],
                                S0=0.002, x_bl=500.0, z_bl=0.0, water_surface_bl="normal")
            s = E(net, SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0), Xi=0.00404, k_w=3.1491e-7, k_n=1e-3, **kw)
            s._Kfp = s._K / nratio
            ys = np.geomspace(1e-5, 2 * H, 400)
            def parts(h):
                W, y, Ac, Rc, Kc, Af, Rf, Kf = s._flow(np.atleast_1d(h), np.array([H]), np.array([b]),
                                                       np.array([Q]), np.array([B]))
                Kc, Kf, Ac, Af, W = Kc[0], Kf[0], Ac[0], Af[0], W[0]
                return Ac, Af, Q * Kc / (Kc + Kf), Q * Kf / (Kc + Kf), W
            def Ea(h):
                Ac, Af, Qc, Qf, W = parts(h)
                return h + (Qc * (Qc / Ac) ** 2 + (Qf * (Qf / Af) ** 2 if Af > 0 else 0.0)) / (2 * g * Q)
            def Ec(h):
                Ac, Af, Qc, Qf, W = parts(h)
                return h + (Qc / Ac) ** 2 / (2 * g)
            def fz(h):
                Ac, Af, Qc, Qf, W = parts(h)
                return 1 - (Qc * (Qc / Ac) ** 2 * b / (g * Ac) + (Qf * (Qf / Af) ** 2 * W / (g * Af) if Af > 0 else 0)) / Q
            dd = lambda f, h: (f(h + 1e-7) - f(h - 1e-7)) / 2e-7
            a = np.array([dd(Ea, H + y) for y in ys]); c = np.array([dd(Ec, H + y) for y in ys]); z = np.array([fz(H + y) for y in ys])
            print("%-14s %6.1f %6.1f | %8.3f %8.3f %8.3f | %.4f" % (label, Bb, Fr, a.min(), c.min(), z.min(), ys[a.argmin()]))
