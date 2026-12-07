"""
Banks that fall along a reach (tests/mixed_regime_cases.py, F_banks_fall: banks from 2 m to 0.3 m between
8 and 12 km of a 20 km reach, channel 100 m, gravel, width mode "fixed"), with the valley widened and the
slope steepened: does the divided channel converge without the stability floor, and how far do the two-flow
depths depart from the divided channel's (with the floor) and where. friction_fit None throughout.
Run: PYTHONPATH=../../src python falling_banks.py
"""
import sys, os, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
warnings.simplefilter("ignore")
import mixed_regime_cases as C

mid = 0.5 * C.LENGTH


def case(Fr, valley):
    return C.Case("bf", "banks fall", ((0.0, C.slope_for_froude(Fr)),), B=valley,
                  H=((0.0, 2.0), (mid - 2000.0, 2.0), (mid + 2000.0, 0.3), (C.LENGTH, 0.3)))


def run(cs, dx, parts, floor):
    s, x = C.solver(cs, dx)
    s.flow_parts = parts
    try:
        return s, x, s.solve_flow(stability_floor=floor, friction_fit=None, store=False)
    except RuntimeError:
        return s, x, None


print(__doc__)
print("in-bank Fr | valley [m] | dx [m] | divided, no floor | divided, floor 0.1 | two, no floor | max |h_two - h_div,floor| [m]")
for Fr in (0.3, 0.5, 0.7):
    for V in (300.0, 1000.0, 3000.0):
        for dx in (10.0, 100.0):
            r = [run(case(Fr, V), dx, p, f)[2] for p, f in (("divided", None), ("divided", 0.1), ("two", None))]
            d = "-" if r[1] is None or r[2] is None else "%.4f" % np.max(np.abs(r[2]["h"] - r[1]["h"]))
            print("%10.1f | %10.0f | %6.0f | %17s | %18s | %13s | %s" % (
                Fr, V, dx, *("converges" if v is not None else "FAILS" for v in r), d), flush=True)

print("\nWhere they differ: depth difference two - divided (floor 0.1) by distance from the onset (the first node over")
print("the banks in the two-flow solve), dx 10 m.")
for Fr, V in ((0.3, 300.0), (0.7, 1000.0), (0.7, 3000.0)):
    s, x, a = run(case(Fr, V), 10.0, "divided", 0.1)
    s, x, b = run(case(Fr, V), 10.0, "two", None)
    H = s.z_f - s.z_t
    on = np.flatnonzero(b["h"] - H > 0)[0]
    d = b["h"] - a["h"]
    dist = x - x[on]
    print("in-bank Fr %.1f, valley %.0f m: onset at x = %.0f m (divided: %.0f m); nodes floored (divided): %d" % (
        Fr, V, x[on], x[np.flatnonzero(a["h"] - H > 0)[0]], int(a["floored"].sum())))
    for lo, hi in ((-20000, -3000), (-3000, -1000), (-1000, -300), (-300, -100), (-100, 0), (0, 100), (100, 300),
                   (300, 1000), (1000, 3000), (3000, 20000)):
        m = (dist >= lo) & (dist < hi)
        if m.any():
            j = np.flatnonzero(m)[np.argmax(np.abs(d[m]))]
            print("   %6d to %6d m from the onset: max |dh| %.2e m (two %s the divided)" % (
                lo, hi, abs(d[j]), "above" if d[j] > 0 else "below"))
    print("   floodplain share, nodes onset-2 to onset+6:", np.array2string(b["floodplain_share"][on - 2:on + 7], precision=4))
    print("   max Froude channel, floodplain (two): %.3f %.3f" % (b["froude_channel"].max(), b["froude_floodplain"].max()))
