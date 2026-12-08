"""The floor's stability quantity n on the two-range section (TWO_STEEP, 5-m nodes, the
head node of a 100-m reach) under "exact" and "section": raw and floored, on fine depths;
where e = dE/dh = 0 and where Fr_c = 1 (the kink `_floor_kink` gives)."""
import sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
import mixed_regime_cases as C
import test_fixed_channel_flow as T

C.LENGTH = 100.0
for length in ("exact", "section"):
    s, x = C.solver(T.TWO_STEEP, T.DX_TWO)
    s._friction_fit, s._fit_length = T.FIT, length
    H = s.z_f - s.z_t
    print("== %s: bank height %.4f m, normal depth %.4f m" % (length, H[0], s.h[0]))
    depths = np.linspace(0.1, 1.0, 9001)
    n_raw = np.array([T._stability_quantity(s, d / s.h)[0] for d in depths])
    s._energy_floor = T.FLOOR
    n_fl = np.array([T._stability_quantity(s, d / s.h)[0] for d in depths])
    t = s._floor_table(np.maximum(H, 0.0), s.b, T.FLOOR)
    print("  floor edges (node 0):", t["edges"][0], "unstable:", t["unstable"][0], "kink:", t["kink"][0])
    under = n_raw < T.FLOOR
    ch = np.flatnonzero(under[1:] != under[:-1])
    print("  raw n < mu changes at depths:", depths[ch])
    print("  least floored n %.5f at %.4f m" % (n_fl.min(), depths[n_fl.argmin()]))
    bad = n_fl < T.FLOOR - 1e-4
    if bad.any():
        print("  floored n < mu - 1e-4 over", depths[bad].min(), "-", depths[bad].max(), "(%d pts)" % bad.sum())
    print("  the floor's corners (node 0):", np.round([np.atleast_1d(k)[0] for k in
                                                     (t["kink"] if isinstance(t["kink"], list) else [t["kink"]])], 6))
    if length == "section":
        e = s._section_e_s(depths, np.full(depths.size, H[0]), np.full(depths.size, s.b[0]),
                           np.full(depths.size, s._Qn[0]), np.full(depths.size, s._Bn[0]))[0]
        z = np.flatnonzero(np.sign(e[1:]) != np.sign(e[:-1]))
        print("  e of the section = 0 between depths:", [(round(depths[i], 4), round(depths[i + 1], 4)) for i in z])
