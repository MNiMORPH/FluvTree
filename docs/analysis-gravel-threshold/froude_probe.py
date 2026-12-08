"""Froude numbers over the cells of the slow stretch, and how the specific energy
answers to depth there. Same run as water_surface_probe.py, at 70 yr.
For cells 0 to 9: valley-floor slope to the next cell; Froude number of the
channel's own flow (its mean velocity over (g h)**0.5) and of the floodplain's
(over (g y)**0.5); the section's velocity-head coefficient alpha times mean
velocity head over the depth, alpha u**2 / (2 g h); and dE/dh, the change of the
section's specific energy per change of depth at fixed bank height and width (1
with no velocity head; 0 at critical flow; negative beyond it).
Also: for the gravel resistance law, normal flow of depth h on slope S has
Fr = S**0.5 (h / D)**(1/6) / 0.17, so Fr = 1 at S = (0.17 / (h / D)**(1/6))**2.
Run: PYTHONPATH=../../src python froude_probe.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._width_relaxed = True
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__)
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    s.evolve(nt=70, dt=YR)
print("warnings issued by the solver in 70 yr: %d%s" % (len(w), "" if not w else "; first: " + str(w[0].message)[:100]))
H = s.z_f - s.z_t; Hp = np.maximum(H, 0)
W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(s.h, Hp, s.b, s._Qn, s._Bn)
Kt = K_c + K_f; uc = s._Qn * K_c / Kt / A_c
with np.errstate(divide="ignore", invalid="ignore"):
    uf = np.where(y > 0, s._Qn * K_f / Kt / np.where(y > 0, A_f, 1), 0.0)
sec = s._section(s.h, H, s.b); e = 1e-6
sec2 = s._section(s.h + e, H, s.b)
dE = (sec2["E"] - sec["E"]) / e
L = s._Ldown
print("cell  dzf/dx   h      y_fp   b       Fr channel  Fr floodplain  velocity head / depth   dE/dh")
for j in range(10):
    print("%3d  %.5f  %.3f  %.3f  %7.2f   %.3f       %s          %.3f               %+.3f" % (
        j, (s.z_f[j] - s.z_f[j + 1]) / L[j], s.h[j], y[j], s.b[j], uc[j] / np.sqrt(c.g * s.h[j]),
        "%.3f" % (uf[j] / np.sqrt(c.g * y[j])) if y[j] > 0 else "  -  ", (sec["E"][j] - s.h[j]) / s.h[j], dE[j]))
for h in (0.17, 0.4, 0.6):
    print("normal flow %.2f m deep reaches Fr = 1 at a slope of %.5f (%.2f times the starting 0.005)" % (h, (0.17 / (h / c.D) ** (1 / 6.0)) ** 2, (0.17 / (h / c.D) ** (1 / 6.0)) ** 2 / 0.005))
