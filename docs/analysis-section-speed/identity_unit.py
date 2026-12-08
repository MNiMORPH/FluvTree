"""The stacked secants against the reference (``_section_fast = False``): _section_e_s and
_fit_ratio (divided, "section") on the light Y's nodes, at 2001 depths per node from 0.01 to 3 times
the bank height, plain and scaled forms, with and without Debord's drag. Prints the number of values
that differ bitwise (and the largest difference)."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
import test_two_flow as T

for form in ("plain", "scaled"):
    for inter in (None, "debord"):
        net, s = T._beaver_y("divided")
        s.hydraulics_form = form
        if inter:
            s.floodplain_interaction = inter
        Hp = np.maximum(s.z_f - s.z_t, 0.0)
        hh = Hp[None, :] * np.linspace(0.01, 3.0, 2001)[:, None] + 1e-3
        a = (s, (hh, Hp, s.b, s._Qn, s._Bn))
        out = {}
        for stacked in (True, False):
            s._section_fast = stacked
            out[stacked] = list(s._section_e_s(*a[1])) + list(s._fit_ratio(*a[1]))
        nd = sum(int(np.sum(x != y)) for x, y in zip(out[True], out[False]))
        md = max(float(np.max(np.abs(np.asarray(x, float) - np.asarray(y, float)))) for x, y in zip(out[True], out[False]))
        print("%-6s %-7s %d values, %d differ, max |diff| %.1e" % (form, inter, sum(np.size(x) for x in out[True]), nd, md))
