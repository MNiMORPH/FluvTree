"""Diagnostic (c): the light Beaver Y from a spun-up start. The Y (divided channel; friction_fit as
the argument, "none" or "fit") is run from the solver's normal-flow start in steps of 0.005 yr until
the channel bed changes by less than `tol` per 0.1 yr everywhere (or T_MAX yr), printing the largest
rate on the way; the spun-up state is saved (spunup_<fit>.npz). From it: one step of 0.1 yr, and the
same 0.1 yr in 20 steps, the change of the channel bed at nodes 4-9 and its odd-even amplitude over
nodes 5-9.
Run: python diag_c_spunup.py [none|fit] [T_MAX yr, default 10]
"""
import os, sys, warnings
import numpy as np
from reach import oe_amp, YR
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
HERE = os.path.dirname(os.path.abspath(__file__))
fit = (sys.argv[1] if len(sys.argv) > 1 else "none") == "fit"
FIT = 10.0 / 3.0 if fit else None
T_MAX = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0   # yr (a 20-yr run failed at about 17 yr: supercritical at node 7)
DT, TOL = 0.005, 1e-3                          # yr, m per 0.1 yr
tag = "fit" if fit else "none"
path = os.path.join(HERE, "spunup_%s_%gyr.npz" % (tag, T_MAX))


def fresh():
    net, s = Y.build("divided")
    s._friction_fit = FIT
    return net, s


net, s = fresh()
if os.path.exists(path):
    d = np.load(path)
    s.z_t, s.z_f, s.b, s.h = d["zt"], d["zf"], d["b"], d["h"]
    print("spun-up state read from", path, "t =", float(d["t"]), "yr")
else:
    t, k = 0.0, 0
    while t < T_MAX - 1e-9:
        z0 = s.z_t.copy()
        s.evolve(20, DT * YR)                  # 0.1 yr
        t += 20 * DT
        rate = np.abs(s.z_t - z0)
        k += 1
        if k % 10 == 0 or rate.max() < TOL:
            print("t %.1f yr  largest |dz_t| per 0.1 yr %.2e m at node %d; creek dz_t 5-9 last 0.1 yr %s; y 5-9 %s"
                  % (t, rate.max(), rate.argmax(), (s.z_t - z0)[5:10], (s.h - s.z_f + s.z_t)[5:10]))
            sys.stdout.flush()
        if rate.max() < TOL:
            break
    np.savez(path, zt=s.z_t, zf=s.z_f, b=s.b, h=s.h, t=t)
state = (s.z_t.copy(), s.z_f.copy(), s.b.copy(), s.h.copy())
print("spun-up: y 4-9 %s  b 4-9 %s" % ((s.h - s.z_f + s.z_t)[4:10], s.b[4:10]))
for N in (1, 20):
    net, s = fresh()
    s.z_t, s.z_f, s.b, s.h = (a.copy() for a in state)
    z0 = s.z_t.copy()
    parts = 0
    for _ in range(N):
        s.evolve(1, 0.1 * YR / N)
        parts += s.last_substeps
    d = s.z_t - z0
    print("from the spun-up state, 0.1 yr in %2d steps (%d parts): dz_t 4-9 %s  odd-even amplitude 5-9 %.2e m"
          % (N, parts, d[4:10], oe_amp(d, np.arange(5, 10))))
