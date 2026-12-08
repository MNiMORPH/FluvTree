"""At the end state of the two-flow modal one-step run (diag_two_ratios.py), per node 5-9: the two-row
system's coefficients (c2 = det M; M = d(l_c, l_f)/d(h, sigma)), the depth mode's length lam_h, the
split mode's lam_s, phi; per reach: psi_h, psi_s, Psi. Then the departure ratios A_8..A_6 with the
modal weights recomputed at the state (as solve_flow does) against: every reach's Psi = I (the
upper node's slopes alone) and Psi = I/2 (the trapezoid), held through the solve.
Run: python diag_two_modes.py
"""
import warnings
import numpy as np
from reach import YR
import beaver_y as Y
from diag_two_march import ratios
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)
print(__doc__)
net, s = Y.build("two")
s._friction_fit, s.depth_weight = 10.0 / 3.0, "modal"
s.evolve(1, 0.1 * YR)
H = np.maximum(s.z_f - s.z_t, 0.0)
p = s._parts_two(s.h, s._sig, H, s.b, s._Qn, s._Bn)
lam_h, lam_s, P = s._modes_two(p)
c2 = p["dlc_dh"] * p["dlf_ds"] - p["dlc_ds"] * p["dlf_dh"]
print("y      ", (s.h - H)[5:10])
print("dlc_dh ", p["dlc_dh"][5:10], " dlc_ds", p["dlc_ds"][5:10])
print("dlf_dh ", p["dlf_dh"][5:10], " dlf_ds", p["dlf_ds"][5:10])
print("c2     ", c2[5:10])
print("lam_h  ", lam_h[5:10], " lam_s", lam_s[5:10])
psi_h, psi_s, Psi = s._modal_weights(s.h, s._sig, s.z_f - s.z_t, s.b)
inn = list(s._inn)
for k in range(5, 9):
    r = inn.index(k)
    print("reach %d-%d psi_h %.4f psi_s %.4f Psi %s" % (k, k + 1, psi_h[r], psi_s[r], Psi[r].ravel()))
print("A_9..6 modal (recomputed)", ratios(s))
orig = s._modal_weights
for name, val in (("Psi = I", 1.0), ("Psi = I/2", 0.5)):
    def held(h, sig, H, b, val=val):
        a, b2, Ps = orig(h, sig, H, b)
        Ps = np.zeros_like(Ps); Ps[:, 0, 0] = Ps[:, 1, 1] = val
        return a, b2, Ps
    s._modal_weights = held
    print("A_9..6 %-9s" % name, ratios(s))
s._modal_weights = orig
