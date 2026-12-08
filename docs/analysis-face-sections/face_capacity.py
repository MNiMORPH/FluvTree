"""What section stands between a sheet-flow cell and a channel cell?  Cells 4 (at
the notch) and 5 (channel) of the sand river at 40.5 yr in the run with sediment
taken from the upstream cell (../analysis-stage3-closing/
fill_steepen_reopen_sand_0.1.txt; bank height, flow depth and width as printed
there).  The face has the mean bank height and width of the two.  Three choices for
its flow depth and friction slope; per choice: friction slope, flow depth [m], share
of the water over the floodplain, channel load, floodplain load, their sum [m3/s]."""
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["sand"]; c = r["c"]
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.1, k_w=k_w_for_widening_time(r, 1e-6))
print(__doc__)
H = np.array([0.0005, 2.7293]); h = np.array([0.9760, 2.9336]); b = np.array([0.001, 4229.9])
Q = np.full(2, r["Q"]); B = np.full(2, r["B"])
x = s._section(h, H, b, Q, B)
row = "%-58s S %.3e  h %6.3f  phi %.3f  Qc %.3f  Qf %.3f  sum %.3f"
for k, lab in enumerate(("cell 4 (sheet), its own section", "cell 5 (channel), its own section")):
    print(row % (lab, x["S"][k], h[k], x["phi"][k], x["Qc"][k], x["Qf"][k], x["Qc"][k] + x["Qf"][k]))
Hf, bf, hm, Sm = H.mean(keepdims=True), b.mean(keepdims=True), h.mean(keepdims=True), x["S"].mean()
f = s._section(hm, Hf, bf, Q[:1], B[:1])
print(row % ("face: mean depth; slope at which it carries Q", f["S"][0], hm[0], f["phi"][0], f["Qc"][0], f["Qf"][0], f["Qc"][0] + f["Qf"][0]))
fl = s._flow(hm, Hf, bf, Q[:1], B[:1])
Qc = bf * c._unit_sediment_discharge(fl[3], Sm); Qf = fl[0] * c._unit_sediment_discharge(fl[6], Sm)
print(row % ("face: mean depth; mean of the two slopes (does not carry Q)", Sm, hm[0], fl[7][0] / (fl[4][0] + fl[7][0]), Qc[0], Qf[0], Qc[0] + Qf[0]))
for lab, Sx in (("face: depth that carries Q at the mean of the two slopes", Sm),
                ("face: depth that carries Q at the sheet cell's slope", x["S"][0])):
    hf = np.array([brentq(lambda hh: (lambda F: (F[4] + F[7])[0] * Sx ** 0.5 - Q[0])(s._flow(np.array([hh]), Hf, bf, Q[:1], B[:1])), 0.01, 50)])
    f = s._section(hf, Hf, bf, Q[:1], B[:1])
    print(row % (lab, f["S"][0], hf[0], f["phi"][0], f["Qc"][0], f["Qf"][0], f["Qc"][0] + f["Qf"][0]))
