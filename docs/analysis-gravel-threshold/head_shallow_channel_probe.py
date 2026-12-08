"""What holds the head's shallow channel? Gravel fill case as fill_through_probe.py
(no relief), the solver's own stepping to 1 yr, then half a year more. For the
head cell (0), at 1 yr: the supply and how the head section divides it between
channel and floodplain; what leaves through the face below in the channel and
over the floodplain; the exchange from channel to floodplain over the cell,
L X (positive: to the floodplain) [all m3/s]; Shields stress of the channel and
of the floodplain flow over the critical value; rate of change of the width
[m/yr]. Then, over the half year after: rise of the thalweg and of the floodplain
[m/yr], and the rise that the supply alone would give if spread over the valley
floor of the cell.
Run: PYTHONPATH=../../src python head_shallow_channel_probe.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-gravel-threshold')
from fill_through_probe import make, YR
warnings.simplefilter("ignore")
print(__doc__)
s = make(); c = s.closure
s.evolve(nt=1, dt=YR)
H = s.z_f - s.z_t; sec = s._section(s.h, H, s.b)
Sf = s._face_slope(s.z_t, sec); f, _ = s._faces(s.h, H, s.b, sec, Sf)
a = s._arriving(f, sec["share"]); j = 0; sup = s._supply[j]
tau = lambda R, S: R * S / (c.R * c.D) / c.tau_star_c
y = sec["y"][j]
print("at 1 yr, head cell: bank height %.4f m, width %.2f m of %.0f m, depth in channel %.4f m, over floodplain %.4f m, friction slope %.5f" % (H[j], s.b[j], s._Bn[j], s.h[j], y, sec["S"][j]))
print("supply %.5f m3/s: to the channel %.5f, to the floodplain %.5f (floodplain's share %.4f)" % (sup, sup - a["Qf_in"][j], a["Qf_in"][j], a["Qf_in"][j] / sup))
print("leaving through the face below: channel %.5f, floodplain %.5f (together %.3f of the supply)" % (f["Qc"][j], f["Qf"][j], (f["Qc"][j] + f["Qf"][j]) / sup))
print("section at the cell's center: channel load %.6f, floodplain load %.6f m3/s" % (sec["Qc"][j], sec["Qf"][j]))
print("exchange channel to floodplain over the cell, L X: %+.6f m3/s" % (s._Lcell[j] * sec["X"][j]))
print("Shields stress over critical: channel %.3f, floodplain %.3f" % (tau(s.h[j], sec["S"][j]), tau(y, sec["S"][j])))
print("rate of change of width: %+.2f m/yr (widening %.3e, narrowing %.3e per unit coefficient)" % (sec["dbdt"][j] * YR, sec["widening"][j], sec["narrowing"][j]))
zt0, zf0 = s.z_t.copy(), s.z_f.copy()
for _ in range(1):
    s.evolve(nt=1, dt=0.5 * YR)
print("over the next half year: thalweg rises %.4f m/yr, floodplain %.4f m/yr; bank height then %.4f m" % ((s.z_t[j] - zt0[j]) / 0.5, (s.z_f[j] - zf0[j]) / 0.5, s.z_f[j] - s.z_t[j]))
print("the supply spread over the cell's valley floor would raise it %.4f m/yr" % (sup * YR / ((1 - s.lambda_p) * s._Bn[j] * s._Lcell[j])))
