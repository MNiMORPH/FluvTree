"""Block surgery on A = (D - I)/dt of a saved single-reach linearization: which couplings
between z_t, z_f, b the growth needs.   python blocks.py NAME"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
Z = np.load(os.path.join(HERE, "out", "jm_%s.npz" % sys.argv[1]))
D = Z["D"]; m = D.shape[0]; n = m // 3
A = (D - np.eye(m)) / 1e-3
F = {"t": slice(0, n), "f": slice(n, 2 * n), "b": slice(2 * n, 3 * n)}


def rep(lab, M):
    lam = np.linalg.eigvals(M)
    j = np.argsort(-lam.real)[:3]
    print("%-46s Re>0: %3d  top %s" % (lab, (lam.real > 1e-9).sum(),
          ", ".join("%.4g%+.4gi" % (lam[i].real, lam[i].imag) for i in j)))


rep("full A", A)
for a in "tfb":
    for c in "tfb":
        if a != c:
            M = A.copy(); M[F[a], F[c]] = 0
            rep("A with d%s/dt <- %s removed" % (a, c), M)
for a in "tfb":
    rep("block %s%s alone" % (a, a), A[F[a], F[a]])
# subsystems of two fields
for p in ("tb", "fb", "tf"):
    idx = np.r_[F[p[0]], F[p[1]]]
    rep("subsystem (%s, %s) alone" % tuple(p), A[np.ix_(idx, idx)])
# locality of the blocks: largest |entry| by diagonal offset
for blk in ("bb", "bt", "tb", "tt", "bf", "ft"):
    B = A[F[blk[0]], F[blk[1]]]
    mid = n // 2
    row = B[mid]
    print("A_%s row %d (offsets -3..+3): %s" % (blk, mid, np.array2string(row[mid - 3:mid + 4], precision=4)))
