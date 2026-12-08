"""Block surgery in the conserved coordinates (M, z_f, b), M = (b z_t + (B - b) z_f)/B the cell's
mean elevation (what the sediment balance conserves). z_t = (B M - (B - b) z_f)/b, so at fixed M
and z_f a wider channel has a higher thalweg (its bank's material on its bed).
    python blocks_m.py NAME"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
Z = np.load(os.path.join(HERE, "out", "jm_%s.npz" % sys.argv[1]))
D = Z["D"]; m = D.shape[0]; n = m // 3
A = (D - np.eye(m)) / 1e-3
zt, zf, b = Z["z_t"], Z["z_f"], Z["b"]
B = 1e4
H = zf - zt
# dx/dy, x = (z_t, z_f, b), y = (M, z_f, b)
T = np.zeros((m, m)); I = np.arange(n)
T[I, I] = B / b                      # dz_t/dM
T[I, n + I] = -(B - b) / b           # dz_t/dz_f
T[I, 2 * n + I] = H / b              # dz_t/db = (z_f - z_t)/b
T[n + I, n + I] = 1.0
T[2 * n + I, 2 * n + I] = 1.0
Ay = np.linalg.solve(T, A @ T)
F = {"M": slice(0, n), "f": slice(n, 2 * n), "b": slice(2 * n, 3 * n)}


def rep(lab, M_):
    lam = np.linalg.eigvals(M_)
    k = np.argsort(-lam.real)[:3]
    print("%-40s Re>0: %3d  top %s" % (lab, (lam.real > 1e-9).sum(),
          ", ".join("%.4g%+.4gi" % (lam[i].real, lam[i].imag) for i in k)))


rep("full (check)", Ay)
for a in "Mfb":
    rep("block %s alone" % a, Ay[F[a], F[a]])
for a in "Mfb":
    for c in "Mfb":
        if a != c:
            M_ = Ay.copy(); M_[F[a], F[c]] = 0
            rep("d%s/dt <- %s removed" % (a, c), M_)
j = n // 2
print("A_bb (fixed M, z_f) row %d, offsets -3..+3: %s" % (j, np.array2string(Ay[F["b"], F["b"]][j, j - 3:j + 4], precision=4)))
print("A_MM row %d: %s" % (j, np.array2string(Ay[F["M"], F["M"]][j, j - 3:j + 4], precision=4)))
