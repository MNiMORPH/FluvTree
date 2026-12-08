"""The water surface over the cells whose channels alternate in width.
Gravel test river, tapered transport, Xi = 0.01, banks 0.07 yr, no cross-valley
relief, width as a relaxation, states switched between steps; the solver's own
stepping to the years given. For cells 0 to 9 at each: channel bed, floodplain
and water-surface elevations [m]; bank height less the seed's [m]; flow depth in
the channel and over the floodplain [m]; channel width [m]; share of the water
over the floodplain; friction slope of the section; the water-surface slope and
the energy slope to the next cell down; the valley-floor (floodplain) slope to the
next cell down; Froude number of the section's mean flow; and the channel's and
floodplain's load [m3/s].
Run: PYTHONPATH=../../src python water_surface_probe.py 68 70 72 80"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
years = [float(a) for a in sys.argv[1:]]
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._width_relaxed = True
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__)
warnings.simplefilter("ignore")
t = 0.0
for T in years:
    s.evolve(nt=int(round(T - t)), dt=YR); t = T
    H = s.z_f - s.z_t; sec = s._section(s.h, H, s.b)
    ws = s.z_t + s.h; lev = s.z_t + sec["E"]; L = s._Ldown
    A = s.b * s.h + (s._Bn - s.b) * sec["y"]; Top = np.where(sec["y"] > 0, s._Bn, s.b)
    Fr = (s._Qn / A) / np.sqrt(c.g * A / Top)
    print("\nt = %g yr; supply %.4f m3/s; seed height %.4f m; cells closed: %s" % (t, s._supply.sum(), s._seed_height, np.flatnonzero(s._closed).tolist()))
    print("cell   z_t      z_f      water   H-seed   h     y_fp    b      phi    S_f     dws/dx  dE/dx   dzf/dx   Fr    Qc       Qf")
    for j in range(10):
        d = j + 1
        print("%3d %8.3f %8.3f %8.3f %+.3f %.3f %.3f %7.2f %.3f %.5f %.5f %.5f %.5f %.2f %.2e %.2e" % (
            j, s.z_t[j], s.z_f[j], ws[j], H[j] - s._seed_height, s.h[j], sec["y"][j], s.b[j], sec["phi"][j], sec["S"][j],
            (ws[j] - ws[d]) / L[j], (lev[j] - lev[d]) / L[j], (s.z_f[j] - s.z_f[d]) / L[j], Fr[j], sec["Qc"][j], sec["Qf"][j]))
