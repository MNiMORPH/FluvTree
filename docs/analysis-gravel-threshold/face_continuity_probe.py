"""Is what a face carries between what its two cells carry? Gravel fill case as
water_surface_probe.py (no cross-valley relief, width relaxed, seed kept), at
70 yr. For the faces below cells 0 to 9: the value at the cell above, at the
face, and at the cell below, of: channel width b [m]; bank height H [m]; flow
depth in the channel h [m]; water-surface elevation [m]; share of the water over
the floodplain phi; channel load Qc and floodplain load Qf [m3/s]; and the
channel's volume concentration of bed material, Qc / (water in the channel).
"between" is yes where the face's value lies between its two cells' values.
Run: PYTHONPATH=../../src python face_continuity_probe.py"""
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
print(__doc__); warnings.simplefilter("ignore")
s.evolve(nt=70, dt=YR)
H = s.z_f - s.z_t; sec = s._section(s.h, H, s.b)
i, dn = s._inn, s._down[s._inn]
Sf = s._face_slope(s.z_t, sec)
Hf, bf = 0.5 * (H[i] + H[dn]), 0.5 * (s.b[i] + s.b[dn]); Bf = 0.5 * (s._Bn[i] + s._Bn[dn])
hf = s._face_depth(Hf, bf, Bf, s._Qn[i], Sf, 0.5 * (s.h[i] + s.h[dn]))
f = s._section(hf, Hf, bf, s._Qn[i], Bf)
ztf = 0.5 * (s.z_t[i] + s.z_t[dn])
conc = lambda S_, ix=None: S_["Qc"] / ((1 - S_["phi"]) * (s._Qn if ix is None else s._Qn[ix]))
rows = [("b", s.b, bf), ("H", H, Hf), ("h", s.h, hf), ("water surface", s.z_t + s.h, ztf + hf),
        ("phi", sec["phi"], f["phi"]), ("Qc", sec["Qc"], f["Qc"]), ("Qf", sec["Qf"], f["Qf"]),
        ("channel concentration", conc(sec), conc(f, i))]
count = {}
for name, cen, fac in rows:
    print("\n%s: cell above | face | cell below | between" % name)
    n_in = 0
    for k in range(10):
        a, m, d = cen[i[k]], fac[k], cen[dn[k]]
        ok = min(a, d) - 1e-12 <= m <= max(a, d) + 1e-12; n_in += ok
        print("  %2d  %.5g | %.5g | %.5g | %s" % (i[k], a, m, d, "yes" if ok else "NO"))
    count[name] = n_in
print("\nfaces of 10 whose value lies between the two cells':", count)
