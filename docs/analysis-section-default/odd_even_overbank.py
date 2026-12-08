"""Does n mark the odd-even bed mode over the banks? A lone uniform reach at Beaver Creek's discharge
(docs/analysis-bed-odd-even/reach.py), 10 nodes 100 m apart, the banks lowered by y so that normal flow
stands y over them; the fitted weight 10/3 under "exact" and "section". One backward-Euler step of
`dt` (argv[2], yr) with an odd-even bed of amplitude `amp` on nodes 2-7 against the same step without it; Before the bed is perturbed, one step of 1e-6 yr
solves the flow (the build's start is not its solution over the banks: 5 cm lowered gives 1.6 cm). G the
odd-even amplitude after over before on nodes 3-6 (as test_odd_even_bed_mode_in_bank...). Printed with
e, the friction term (psi - 1/2) L s and n = their sum at the middle node's state (`_floor_parts`), and
the depth's odd-even response over the bed's."""
import os, sys, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "analysis-bed-odd-even"))
import numpy as np
import reach as R

YR = R.YR
N, P, M = 10, np.arange(2, 8), np.arange(3, 7)
amp = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-4
dt = (float(sys.argv[2]) if len(sys.argv) > 2 else 0.01) * YR
print("amp %.0e m, dt %.0e yr" % (amp, dt / YR))
print("lowered length    e        fric      n        G        dh/dz(odd-even)")
for y in (-0.3, 0.02, 0.05, 0.1, 0.2, 0.4):
    for length in ("exact", "section"):
        out = []
        for a in (0.0, amp):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                net, s = R.build(n=N, extra=-y, fit=10.0 / 3.0)
                s._fit_length = length
                s.evolve(1, 1e-6 * YR)
                p = np.zeros(N)
                p[P] = a * (-1.0) ** P
                s.z_t, s.z_f = s.z_t + p, s.z_f + p
                before = s.z_t.copy()
                if a == 0.0:
                    j = N // 2
                    Hp = np.maximum(s.z_f - s.z_t, 0.0)
                    e, fr = s._floor_parts(s.h.copy(), Hp, s.b)
                    e, fr = e[j], fr[j]
                    y0 = s.h[j] - Hp[j]
                s.evolve(1, dt)
            out.append((before, s.z_t.copy(), s.h.copy()))
        G = R.oe_amp(out[1][1] - out[0][1], M) / R.oe_amp(out[1][0] - out[0][0], M)
        rh = R.oe_amp(out[1][2] - out[0][2], M) / R.oe_amp(out[1][0] - out[0][0], M)
        print("%.3f   %-8s %+.4f  %+.4f  %+.4f  %+.4f  %+.2f   (y at start %.4f)" % (y, length, e, fr, e + fr, G, rh, y0))
        sys.stdout.flush()
