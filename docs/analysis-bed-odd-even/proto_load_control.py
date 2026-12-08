"""Prototype (no change to src): a part of the march is refused, and halved as a part that did not
converge, where the channel's load at any node changes by more than a factor exp(c) over it:
max |ln(Q_s,c(end) / Q_s,c(start))| > c, Q_s,c the load of the node's own channel section
(`_section`'s Qc), over nodes carrying more than 1e-9 m3/s. The bank top's collapse of the channel's
load (30-fold over 5 cm on Beaver Creek) then has to be crossed in parts short enough to follow it.
c = 1 and 0.5. Light Y (two flows modal; divided exact) one 0.1-yr step, and the 5-node lone
bankfull fill (rise 0.1 m) one 0.1-yr step, against their 200-step runs (diag_short_fill_output.txt,
diag_options_output.txt).
Run: python proto_load_control.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
import beaver_y as Y
from proto_projector import flips
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def guard(s, c):
    inner = s._newton

    def load(zt, zf, h, b):
        return s._section(h, zf - zt, b)["Qc"]

    def newton(dt, tol, max_iter):
        q0 = load(s.z_t, s.z_f, s.h, s.b)
        out = inner(dt, tol, max_iter)
        zt, zf, h, b, ok, norm = out
        if ok and dt > 1e-5 * YR:
            q1 = load(zt, zf, h, b)
            on = (q0 > 1e-9) & (q1 > 1e-9)
            if np.any(np.abs(np.log(q1[on] / q0[on])) > c):
                return zt, zf, h, b, False, norm
        return out
    s._newton = newton


def build(case):
    if case.startswith("Y"):
        parts = "two" if "two" in case else "divided"
        net, s = Y.build(parts)
        s._friction_fit = 10.0 / 3.0
        if parts == "two":
            s.depth_weight = "modal"
        return s, np.arange(5, 10)
    net, s = reach.build(n=5, rise=0.1, fit=10.0 / 3.0, flow_parts="two" if "two" in case else "divided")
    if "two" in case:
        s.depth_weight = "modal"
    return s, np.arange(5)


if __name__ == "__main__":
    print(__doc__)
    for case in ("Y two modal", "Y divided exact", "fill5 two modal", "fill5 divided exact"):
        for c in (1.0, 0.5):
            s, k = build(case)
            if "two" in case:
                s._sig_now = None
            guard(s, c)
            z0 = s.z_t.copy()
            try:
                s.evolve(1, 0.1 * YR)
                d = s.z_t - z0
                print("%-19s c %.1f (%3d parts) dz_t %s oe %+.4f flips %d" % (
                    case, c, s.last_substeps, d[k], oe_amp(d, k), flips(d[k])))
            except Exception as e:
                print("%-19s c %.1f FAILED %s" % (case, c, str(e)[:70]))
