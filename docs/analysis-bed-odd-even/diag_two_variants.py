"""Variants of the modal weight at the end state of the two-flow modal one-step run (as
diag_two_modes.py): the departure ratios A_9..6 (diag_two_march.ratios) with Psi formed as
  as built: (1 - psi_s) I + (psi_h + psi_s - 1) (P_h(up) + P_h(down)) / 2
  P up:     ... P_h(up) alone;   P down: ... P_h(down) alone
  psi_h I:  (1 - psi_s) I + (psi_h + psi_s - 1) I (each part's own slope, the depth mode's weight)
Run: python diag_two_variants.py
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
orig = s._modal_weights


def variant(kind):
    def w(h, sig, H, b):
        Q, B = s._Qn, s._Bn
        p = s._parts_two(h, sig, np.maximum(H, 0.0), b, Q, B)
        lam_h, lam_s, P = s._modes_two(p)
        lam_h = lam_h * (10.0 / 3.0) / s._friction_fit
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        psi_h = s._split_pair(lam_h[i], lam_h[dn], L[i])[0]
        psi_s = s._split_pair(lam_s[i], lam_s[dn], L[i])[0]
        Pm = {"up": P[i], "down": P[dn], "I": np.broadcast_to(np.eye(2), P[i].shape)}[kind]
        Psi = (psi_h + psi_s - 1.0)[:, None, None] * Pm
        Psi = Psi.copy()
        Psi[:, 0, 0] += 1.0 - psi_s
        Psi[:, 1, 1] += 1.0 - psi_s
        return psi_h, psi_s, Psi
    return w


print("as built ", ratios(s))
for kind in ("up", "down", "I"):
    s._modal_weights = variant(kind)
    print("%-9s" % kind, ratios(s))
