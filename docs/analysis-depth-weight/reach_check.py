"""
Step 1b: the depth mode measured in solves. A uniform reach with Beaver Creek's section (sand, channel
15.04 m, banks 0.4274 m, valley 500 m, S 0.00238; width held), cells L, 60 nodes, discharge of normal
flow y over the banks, the water level at base level 1 mm above the normal water surface. The departure
d_j = h_j - h_normal decays UPSTREAM from the outlet; printed: the ratio d_j / d_j+1 over the five nodes
above the outlet node (the depth mode's factor per cell upstream), and the prediction of modes.py for the
same weighting (linearized), and exp(-L / lam_h).
Methods: two-fit-split (the build: S_bar, psi_h of h / (kappa S)); trial sbar.K; trial sbar (exact lengths);
trial modal. Each trial is started from the build's solution (a start exactly at the bank top does not
converge with the trial's lengths: step 2). Also two-split (psi_h 1/2) and the divided channel (fit 10/3,
no floor).
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow python reach_check.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
import trial_modal as TM
import modes as MD
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

H, b, BV, S0 = None, None, BY.BV, BY.S2


def section():
    net, s = BY.build("two")
    return float((s.z_f - s.z_t)[7]), float(s.b[7])


def make(parts, Q, L, n=60):
    x = np.arange(n) * L
    zt = S0 * (x[-1] + L - x)
    nw = build_network([[]], [[]], x=[x], z=[zt + H], Q=[np.full(n, Q)], B=[np.full(n, BV)], x_bl=x[-1] + L,
                       z_bl=H, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(n, b))
    nw.set_segment_field(0, "thalweg", zt)
    return nw, E(nw, BY.CL, Xi=0.00404, width="fixed", water_level="normal", flow_parts=parts)


def one(v):
    return np.array([float(v)])


if __name__ == "__main__":
    print(__doc__)
    H, b = section()
    print("H %.4f m, b %.3f m" % (H, b))
    sm, *_ = MD.beaver()
    for y in (0.003, 0.01, 0.03, 0.1):
        g = sm._geometry_two(one(H + y), one(H), one(b), one(BV))
        Q = float((g["K_c"][0] + g["K_f"][0]) * np.sqrt(S0))
        a = MD.analyse(sm, H, b, BV, S0, y)
        for L in (20.0, 100.0):
            print("\ny %.3f m over the banks, L %g m: lam_h %.4g m, exp(-L/lam_h) %.3g" % (
                y, L, a["lam_h"], np.exp(-L / a["lam_h"])))
            hn = H + y
            for tag, parts, fit, split, trial, opt in (
                    ("div fit", "divided", 10 / 3, None, None, None),
                    ("two-split 1/2", "two", None, "fitted", None, "split.5"),
                    ("two-fit-split", "two", 10 / 3, "fitted", None, "split.div"),
                    ("T sbar.K", "two", 10 / 3, None, "sbar.K", "split.K"),
                    ("T sbar", "two", 10 / 3, None, "sbar", "split.ex"),
                    ("T modal", "two", 10 / 3, None, "modal", "modal")):
                nw, s = make(parts, Q, L)
                s.split_weight = split
                nw.set_water_surface_bl(float(s.z_t[s._out] + hn + 0.001))
                try:
                    if trial is None:
                        o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
                        h = o["h"]
                    else:
                        nw0, s0 = make(parts, Q, L)
                        s0.split_weight = "fitted"
                        nw0.set_water_surface_bl(float(s0.z_t[s0._out] + hn + 0.001))
                        o0 = s0.solve_flow(stability_floor=None, friction_fit=fit, store=True)
                        TM.attach(s0, trial)
                        s0.split_weight = None
                        s0._friction_fit, s0._outlet_fit = fit, True
                        h, sg, ok = s0._flow_once_two(o0["h"].copy(), s0._sig.copy(), 1e-11, 80)
                        if not ok:
                            raise RuntimeError("trial did not converge")
                except RuntimeError as e:
                    print("  %-14s FAILED %s" % (tag, str(e)[:60]))
                    continue
                d = h - hn
                o_ = s._out
                ratios = d[o_ - 5:o_] / d[o_ - 4:o_ + 1]
                pred = MD.factors(a, L, opt)[0] if opt else np.nan
                print("  %-14s d at outlet node %.3e | ratios upstream %s | predicted %.3g" % (
                    tag, d[o_], np.array2string(ratios[::-1], precision=3), pred), flush=True)
