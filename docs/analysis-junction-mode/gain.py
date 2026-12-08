"""The width's own rate along the mass-conserving direction: widen by db at a fixed mean
elevation (b z_t + (B - b) z_f)/B and fixed z_f, so the thalweg rises by H db / b (the bank's
material goes to the bed). G = A_bb + (H/b) A_bt at the middle node, against the largest Re of A."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for name in sys.argv[1:]:
    Z = np.load(os.path.join(HERE, "out", "jm_%s.npz" % name))
    D = Z["D"]; m = D.shape[0]; n = m // 3; j = n // 2
    A = (D - np.eye(m)) / 1e-3
    H = (Z["z_f"] - Z["z_t"])[j]; b = Z["b"][j]
    Abb, Abt, Att, Atb = A[2*n+j, 2*n+j], A[2*n+j, j], A[j, j], A[j, 2*n+j]
    G = Abb + H / b * Abt
    print("%-28s H %.3f h %.3f b %.1f: A_bb %.4g  A_bt %.4g  (H/b)A_bt %.4g  G %.4g /yr;  A_tt %.4g  A_tb %.4g;  max Re A %.4g"
          % (name, H, Z["h"][j], b, Abb, Abt, H / b * Abt, G, Att, Atb, np.linalg.eigvals(A).real.max()))
