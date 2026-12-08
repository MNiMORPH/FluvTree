"""The light Y's one 0.1-yr step (N = 1) against 0.1 yr in 200 steps, under existing options that
act on the bank top's false control (dE/dh of the divided section near zero just over the banks,
diag_kink.py): the stability floor in evolve (stability_floor = 0.1), a floodplain with relief
(0.1 m), and two flows (no fit; modal). Odd-even amplitude over nodes 5-9.
Run: python diag_options.py
"""
import warnings
import numpy as np
from reach import YR, oe_amp
import beaver_y as Y
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)


def build(parts, fit, floor=None, relief=0.0, dw=None):
    net, s = Y.build(parts)
    if floor is not None or relief:
        s = E(net, Y.CL, resume=True, flow_parts=parts, stability_floor=floor, floodplain_relief=relief, **Y.KW)
    s._friction_fit = fit
    if dw:
        s.depth_weight = dw
    return s


CASES = (("divided", None, dict()), ("divided", 10 / 3, dict()),
         ("divided", None, dict(floor=0.1)), ("divided", 10 / 3, dict(floor=0.1)),
         ("divided", None, dict(relief=0.1)), ("divided", 10 / 3, dict(relief=0.1)),
         ("two", None, dict()), ("two", 10 / 3, dict(dw="modal")))

if __name__ == "__main__":
    print(__doc__)
    for parts, fit, kw in CASES:
        for N in (1, 200):
            try:
                s = build(parts, fit, **kw)
                z0 = s.z_t.copy()
                tot = 0
                for _ in range(N):
                    s.evolve(1, 0.1 * YR / N)
                    tot += s.last_substeps
                d = s.z_t - z0
                print("%-8s fit %-5s %-14s N %3d (%3d parts) dz_t 4-9 %s  oe %+.4f  y 5-9 %s" % (
                    parts, fit and "10/3", kw, N, tot, d[4:10], oe_amp(d, np.arange(5, 10)),
                    (s.h - s.z_f + s.z_t)[5:10]))
            except Exception as e:
                print("%-8s fit %-5s %-14s N %3d FAILED %s" % (parts, fit and "10/3", kw, N, str(e)[:70]))
