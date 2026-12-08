"""The K = 64 one-part map D (dt = 5/64 yr) at a state from out/lin_KEY.npz: its eigenvalues
of largest |mu|, and for each real one with mu < -1 the fields and nodes it lives on.

    python mu64.py KEY"""
import os
import sys
import numpy as np
from common import HERE

key = sys.argv[1]
L = np.load(os.path.join(HERE, "out", "lin_%s.npz" % key))
n = L["x0"].size // 3
H = L["x0"][n:2 * n] - L["x0"][:n]
mu, W = np.linalg.eig(L["D_K64"])
o = np.argsort(-np.abs(mu))
print("%s: D at dt = 5/64 yr; %d eigenvalues with |mu| > 1.001; largest |mu|: %s" % (
    key, int(np.sum(np.abs(mu) > 1.001)),
    ", ".join("%.5g%+.4gi (|%.5g|)" % (m.real, m.imag, abs(m)) for m in mu[o[:6]])))
neg = [i for i in o if abs(mu[i].imag) < 1e-9 and mu[i].real < -1]
print("real mu < -1: %s" % (", ".join("%.5g" % mu[i].real for i in neg) or "none"))
for i in neg[:2]:
    v = W[:, i].real
    v = v / v[np.argmax(np.abs(v))]
    for f, name in enumerate(("z_t", "z_f", "b")):
        w = v[f * n:(f + 1) * n]
        big = np.argsort(-np.abs(w))[:7]
        print("   mu %.4g %s (max %.3g): %s" % (mu[i].real, name, np.abs(w).max(), ", ".join(
            "%d %.3g (H %.3g)" % (j, w[j], H[j]) for j in big)))
