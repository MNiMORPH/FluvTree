"""Two flows with the modal weight (fit 10/3) on the light Y's one 0.1-yr step, solve by solve: each
part's length, convergence, the change of the channel bed at nodes 5-9, the depth over the banks y
and the floodplain's share phi at its end; and, at the start and after each converged part, the
flow's departure ratio per node measured on the solver itself: the steady flow (solve_flow, the
part's options, store=False) with the thalweg and floodplain of node 9 raised 1 mm against
without, A_k = dh_{k-1} / dh_k for k = 9, 8, 7, 6 (how a departure at node k reaches the node
above it). The same for the divided channel with `_fit_length = "section"`.
Run: python diag_two_march.py
"""
import warnings
import numpy as np
from reach import YR, oe_amp
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def ratios(s):
    keep = (s.z_t.copy(), s.z_f.copy(), s.h.copy())
    sig = getattr(s, "_sig", None)
    sig = None if sig is None else sig.copy()
    try:
        a = s.solve_flow(stability_floor=None, friction_fit=s._friction_fit, store=False)["h"]
        zt, zf = keep[0].copy(), keep[1].copy()
        zt[9] += 1e-3
        zf[9] += 1e-3
        s.z_t, s.z_f = zt, zf
        b = s.solve_flow(stability_floor=None, friction_fit=s._friction_fit, store=False)["h"]
        dh = b - a
        return np.array([dh[k - 1] / dh[k] for k in (9, 8, 7, 6)])
    except Exception as e:
        return "flow failed: %s" % str(e)[:50]
    finally:
        s.z_t, s.z_f, s.h = keep
        if sig is not None:
            s._sig = sig


def share(s):
    H = np.maximum(s.z_f - s.z_t, 0.0)
    if s.flow_parts == "two":
        return s._sig * s._geometry_two(s.h, H, s.b, s._Bn)["K_f"] / s._Qn
    return s._section(s.h, s.z_f - s.z_t, s.b)["phi"]


if __name__ == "__main__":
    print(__doc__)
    for parts, length in (("two", "exact"), ("divided", "section")):
        net, s = Y.build(parts)
        s._friction_fit = 10.0 / 3.0
        if parts == "two":
            s.depth_weight = "modal"
        else:
            s._fit_length = length
        print("%s %s; at the start A_9..6 %s" % (parts, "modal" if parts == "two" else length, ratios(s)))
        z_start = s.z_t.copy()
        inner = s._newton

        def logged(dt, tol, max_iter, s=s, inner=inner):
            z0 = s.z_t.copy()
            out = inner(dt, tol, max_iter)
            zt, zf, h, b, ok, norm = out
            print("  part %.5f yr %-5s |res| %.1e  dz_t 5-9 %s  y 5-9 %s" % (
                dt / YR, ok, norm, (zt - z0)[5:10], (h - zf + zt)[5:10]))
            return out
        s._newton = logged
        # after each accepted part: the share and the ratios
        fin = s._finish_step

        def finish(s=s, fin=fin):
            fin()
            print("     accepted: phi 5-9 %s  A_9..6 %s" % (share(s)[5:10], ratios(s)))
        s._finish_step = finish
        s.evolve(1, 0.1 * YR)
        d = s.z_t - z_start
        print("  total dz_t 5-9 %s  odd-even %+.4f" % (d[5:10], oe_amp(d, np.arange(5, 10))))
