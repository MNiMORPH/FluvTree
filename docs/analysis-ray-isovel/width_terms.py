"""
The width law's two terms at the head of the aggrading cobble case
(docs/analysis-floor-mobile-bed/steep_cases.py, dynamic, uniform, supply 1.25,
1,000-m nodes) at its starting state, for a thalweg raised against its banks
by delta (the bank height H less delta, the depth and width as they are),
with the trial `_bank_strip_relief` off and on. Printed for node 0: widening
and narrowing as the section gives them, k_w times widening and k_n times
narrowing [m/s], their difference dbdt [m/s] and in m/yr.
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-ray-isovel/width_terms.py
"""
import warnings
import numpy as np
import steep_cases as SC
from test_dynamic_against_base import YR

warnings.simplefilter("ignore")
s, x = SC.make("dynamic", "uniform", 1000.0, 10000.0, supply=1.25)
H = s.z_f - s.z_t
print(__doc__)
print("k_w %.4g, k_n %.4g, intermittency %g; node 0: H %.4f, h %.4f, b %.1f" % (s.k_w, s.k_n, s.intermittency, H[0], s.h[0], s.b[0]))
print("%7s %6s %12s %12s %12s %12s %12s" % ("delta", "strip", "k_w widen", "k_n narrow", "dbdt [m/s]", "dbdt [m/yr]", "Qc/Qc(0)"))
Qc0 = s._section(s.h, H, s.b)["Qc"][0]
for delta in (0.0, 0.01, 0.05, 0.1, 0.2, 0.4):
    for on in (False, True):
        s._bank_strip_relief = on
        sec = s._section(s.h, H - delta, s.b)
        print("%7.2f %6s %12.4e %12.4e %12.4e %12.3f %12.3f" % (
            delta, on, s.k_w * sec["widening"][0], s.k_n * sec["narrowing"][0], sec["dbdt"][0],
            sec["dbdt"][0] * YR, sec["Qc"][0] / Qc0))
