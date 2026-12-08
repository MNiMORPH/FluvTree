"""Prototype (no change to src): in the two-flow modal weight, the channel row of a reach takes its
upper node's channel slope alone (Psi row 0 = (1, 0)) where the channel's energy level falls with
depth at sigma held at either end (dl_c/dh <= 0: over the banks the floodplain takes discharge
from the channel as the depth rises, diag_two_modes.py: -0.78 to -5.2), the analog for two flows
of the divided channel's `_fit_length = "section"` (weight 1 where e <= 0). Light Y one 0.1-yr
step and 200 steps; departure ratios at the end of the one step.
Run: python proto_channel_row.py
"""
import warnings
import numpy as np
from reach import YR, oe_amp
import beaver_y as Y
from diag_two_march import ratios
from proto_projector import flips
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def patch(s):
    orig = s._modal_weights

    def w(h, sig, H, b):
        psi_h, psi_s, Psi = orig(h, sig, H, b)
        p = s._parts_two(h, sig, np.maximum(H, 0.0), b, s._Qn, s._Bn)
        i = s._inn
        dn = s._down[i]
        neg = (p["dlc_dh"][i] <= 0) | (p["dlc_dh"][dn] <= 0)
        Psi = Psi.copy()
        Psi[neg, 0, 0], Psi[neg, 0, 1] = 1.0, 0.0
        return psi_h, psi_s, Psi
    s._modal_weights = w


if __name__ == "__main__":
    print(__doc__)
    for N in (1, 200):
        net, s = Y.build("two")
        s._friction_fit, s.depth_weight = 10.0 / 3.0, "modal"
        patch(s)
        z0 = s.z_t.copy()
        try:
            tot = 0
            for _ in range(N):
                s.evolve(1, 0.1 * YR / N)
                tot += s.last_substeps
            d = s.z_t - z0
            print("Y N %3d (%3d parts) dz_t 5-9 %s oe %+.4f flips %d  y %s%s" % (
                N, tot, d[5:10], oe_amp(d, np.arange(5, 10)), flips(d[5:10]), (s.h - s.z_f + s.z_t)[5:10],
                ("  A_9..6 %s" % ratios(s)) if N == 1 else ""))
        except Exception as e:
            print("Y N %3d FAILED %s" % (N, str(e)[:80]))
