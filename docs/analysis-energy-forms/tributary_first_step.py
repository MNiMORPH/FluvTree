"""The first parts of the first 5-yr step of the channel-less tributary case
(tributary_cut_probe.py), cells 56 to 62 (59 to 61 stripped; 62 is the trunk's
first cell): after each accepted part, without a channel (1/0), bank height
[m], width [m], friction slope / 1.5e-4, own load and load at the face below
[m3/s], and floodplain elevation less its starting value [m].
Arguments: energy form; face rule.
Run: PYTHONPATH=../../src:../../tests python tributary_first_step.py step upwind2"""
import sys, warnings
import numpy as np
import test_dynamic_confluence as T
warnings.simplefilter("ignore"); np.set_printoptions(linewidth=200)
s = T._twin_tributaries_one_without_a_channel(3); s._energy_form, s._face_rule = sys.argv[1:3]
w = slice(56, 63); z0 = s.z_f.copy(); fin = s._finish_step; count = [0]
def show(tag):
    H = s.z_f - s.z_t; q = s._section(s.h, H, s.b); f = s._faces(s.h, H, s.b, q, s._face_slope(s.z_t, q))[0]
    print(tag); print("  no channel", s._closed[w].astype(int)); print("  bank      ", np.array2string(H[w], precision=3)); print("  width     ", np.array2string(s.b[w], precision=0))
    print("  S / S0    ", np.array2string(q["S"][w] / 1.5e-4, precision=3)); print("  own load  ", np.array2string((q["Qc"] + q["Qf"])[w], precision=4)); print("  face load ", np.array2string((f["Qc"] + f["Qf"])[w], precision=4))
    print("  floodplain", np.array2string((s.z_f - z0)[w], precision=4))
def finished():
    fin(); count[0] += 1
    if count[0] <= 4: show("after part %d (%.3g yr)" % (count[0], s.last_substep_lengths[-1] / T.YR))
s._finish_step = finished
show("start"); print("supply of each tributary %.4f m3/s" % s._supply.max())
for k in range(2): s.evolve(1, 5 * T.YR); print("step %d: formed %d, erased %d, parts %d" % (k, s.last_births, s.last_erased, s.last_substeps))
