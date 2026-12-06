"""
Why the head of tributary 0 (whose supply is unchanged) fills when
tributary 1's supply is raised by 10 % (4:1, 100-m cells, energy junction,
defaults, steps of 0.1 yr; step_dependence_4x1_100_1.1_output.txt). Printed
after each step: along tributary 0, the change of thalweg dz_t and of
floodplain dz_f since the start [m] and the bank height H [m] at its nodes
x = 0, 100, 200, 500, 1000, 1500, 1900 m; and the channel load Qc of its
head node against its supply [m3/s].
Run: PYTHONPATH=src python docs/analysis-mobile-confluence-held/trib0_diag.py
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mobile_confluence as M          # noqa: E402
print(__doc__)
s, supply = M.held("4:1", 100.0, "energy", "defaults")
s.network.set_Q_s_0(supply[s._segs[1]] * 1.1, head=s._segs[1])
zt0, zf0 = s.z_t.copy(), s.z_f.copy()
j = [int(s._starts[0]) + int(v / 100) for v in (0, 100, 200, 500, 1000, 1500, 1900)]
print("supply of tributary 0: %.5e m3/s" % supply[s._segs[0]])
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for k in range(20):
        try:
            s.evolve(1, 0.1 * M.YR)
            note = ""
        except Exception as e:                       # noqa: BLE001
            note = type(e).__name__
        H = s.z_f - s.z_t
        sec = s._section(s.h, H, s.b)
        print("t %.1f yr %s" % ((k + 1) * 0.1, note))
        print("  dz_t " + " ".join("%+.4f" % (s.z_t[i] - zt0[i]) for i in j))
        print("  dz_f " + " ".join("%+.4f" % (s.z_f[i] - zf0[i]) for i in j))
        print("  H    " + " ".join("%.4f" % H[i] for i in j))
        print("  head Qc %.5e Qf %.5e" % (sec["Qc"][j[0]], sec["Qf"][j[0]]))
        if note:
            break
