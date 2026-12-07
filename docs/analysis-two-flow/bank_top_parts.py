"""
The Beaver bank-top node (docs/analysis-subsection-criticality/bank_top_energy.py; b 15 m, banks 0.427 m,
valley 500 m, Q 5.93 m3/s): the derivative in the depth of each part's energy level as the two-flow rows
write it (depth plus the part's own velocity head, ``_parts_two``), with the split held at the divided
channel's split at that depth, against 1 - Fr**2 of the part, and the divided section's dE/dh (alpha form).
Central differences of 1e-7 m.
Run: PYTHONPATH=../../src python bank_top_parts.py
"""
import sys, os, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
warnings.simplefilter("ignore")
import test_two_flow as T

print(__doc__)
s = T._beaver_reach()
one = lambda v: np.array([float(v)])
Hp, b, Bv, Q = one(T.H_BANK), one(T.B_CH), one(T.B_VAL), one(T.Q_BEAVER)
print("%8s %8s | %9s %9s | %9s %9s | %9s" % ("y [m]", "phi", "dlc/dh", "1-Frc^2", "dlf/dh", "1-Frf^2", "dE/dh DCM"))
for y in (0.0005, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1):
    h = T.H_BANK + y
    g = s._geometry_two(one(h), Hp, b, Bv)
    Qf = float(T.Q_BEAVER * g["K_f"][0] / (g["K_c"][0] + g["K_f"][0]))
    Qc = T.Q_BEAVER - Qf

    def lev(hh):
        gg = s._geometry_two(one(hh), Hp, b, Bv)
        p = s._parts_two(one(hh), one(Qf / gg["K_f"][0]), Hp, b, Q, Bv)
        return p["lc"][0], p["lf"][0]
    d = 1e-7
    (cu, fu), (cd, fd) = lev(h + d), lev(h - d)
    E = lambda hh: s._energy_raw(one(hh), Hp, b, Q, Bv)[0]
    print("%8.4f %8.4f | %9.4f %9.4f | %9.4f %9.4f | %9.4f" % (
        y, Qf / T.Q_BEAVER, (cu - cd) / (2 * d), 1 - (Qc / (T.B_CH * h)) ** 2 / (s.g * h), (fu - fd) / (2 * d),
        1 - (Qf / ((T.B_VAL - T.B_CH) * y)) ** 2 / (s.g * y), (E(h + d) - E(h - d)) / (2 * d)))
