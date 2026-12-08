"""Eigen-analysis of out/lin_KEY.npz (lin.py): A = (D - I)/dt at dt = 1e-3 yr, and the
one-part maps D at dt = 5/256 and 5/64 yr. For each leading eigenpair: the fields and nodes
it lives on, its node-to-node alternation, and (A) the backward-Euler factor
1/(1 - lambda dt) it predicts for the three part lengths. Then the departure of K = 256
from K = 64 at t = 0.078 yr (probe_states.npz) in A's eigenbasis.

    python analyze.py KEY"""
import os
import sys
import numpy as np
from common import HERE

key = sys.argv[1]
L = np.load(os.path.join(HERE, "out", "lin_%s.npz" % key))
P = np.load(os.path.join(HERE, "out", "probe_states.npz"))
n = L["x0"].size // 3
x0 = L["x0"]
H = x0[n:2 * n] - x0[:n]
FIELDS = ("z_t", "z_f", "b")
seg = lambda j: "trib0" if j < 31 else ("trib1(stripped)" if j < 62 else "trunk")


def describe(v, tag):
    v = v / v[np.argmax(np.abs(v))]
    parts = []
    for f, name in enumerate(FIELDS):
        w = v[f * n:(f + 1) * n]
        parts.append("%s max %.3g" % (name, np.abs(w).max()))
    print("   %s  (normalized to max 1; b in m per m of z)" % "; ".join(parts))
    for f, name in enumerate(FIELDS):
        w = v[f * n:(f + 1) * n]
        big = np.argsort(-np.abs(w))[:6]
        print("     %s top nodes: %s" % (name, ", ".join(
            "%d[%s] %.3g%+.3gi (H %.3g m)" % (j, seg(j), w[j].real, w[j].imag, H[j]) for j in big)))
        # alternation: share of adjacent pairs among the 10 largest nodes whose real
        # parts have opposite sign, within the node's own segment
        s = np.sort(big)
    return v


def alternation(v, f):
    w = v[f * n:(f + 1) * n]
    w = (w * np.exp(-1j * np.angle(w[np.argmax(np.abs(w))]))).real
    idx = np.argsort(-np.abs(w))[:10]
    pairs = [(j, j + 1) for j in idx if j + 1 in idx and seg(j) == seg(j + 1)]
    opp = sum(np.sign(w[a]) != np.sign(w[b]) for a, b in pairs)
    return opp, len(pairs)


A = L["A1_e3"]
lam, V = np.linalg.eig(A)
order = np.argsort(-lam.real)
print("== %s: A = (D - I)/dt at dt = 1e-3 yr; %d of %d eigenvalues have Re lambda > 0 "
      "(%d with Re > 0.5/yr)" % (key, int(np.sum(lam.real > 0)), lam.size,
                                 int(np.sum(lam.real > 0.5))))
dts = (("K1 part 5 yr", 5.0), ("K64", 5 / 64), ("K256", 5 / 256))
shown = 0
for i in order:
    if lam[i].imag < 0 or shown >= 4:
        continue
    shown += 1
    l = lam[i]
    print("lambda = %.4g%+.4gi /yr; crossing dt (|1 - lambda dt| = 1) = 2 Re/|lambda|^2 = %.4g yr"
          % (l.real, l.imag, 2 * l.real / abs(l) ** 2))
    print("   BE |1/(1 - lambda dt)|: " + ", ".join(
        "%s (lambda dt = %.3g%+.3gi): %.4g" % (nm, (l * d).real, (l * d).imag, abs(1 / (1 - l * d)))
        for nm, d in dts))
    describe(V[:, i], "A")
    for f in (0, 2):
        o, p = alternation(V[:, i], f)
        print("     %s: %d of %d adjacent pairs among its 10 largest nodes alternate in sign" % (FIELDS[f], o, p))
pos = lam.real > 0
print("nodes carried by all %d modes with Re > 0 (sum of |v|^2 over them, z_t field, top 8): " % pos.sum(),
      end="")
Vn = V[:, pos] / np.linalg.norm(V[:, pos], axis=0)
w = np.sum(np.abs(Vn[:n]) ** 2, axis=1)
print(", ".join("%d[%s] %.3g" % (j, seg(j), w[j]) for j in np.argsort(-w)[:8]))
wb = np.sum(np.abs(Vn[2 * n:]) ** 2, axis=1)
print("   b field, top 8: " + ", ".join("%d[%s] %.3g" % (j, seg(j), wb[j]) for j in np.argsort(-wb)[:8]))

for nm in ("K256", "K64"):
    D = L["D_" + nm]
    mu, W = np.linalg.eig(D)
    o = np.argsort(-np.abs(mu))
    print("== one-part map D at %s: %d eigenvalues with |mu| > 1 + 1e-3" % (nm, int(np.sum(np.abs(mu) > 1.001))))
    shown = 0
    for i in o:
        if mu[i].imag < 0 or shown >= 3:
            continue
        shown += 1
        print("mu = %.5g%+.4gi (|mu| %.5g)" % (mu[i].real, mu[i].imag, abs(mu[i])))
        describe(W[:, i], nm)
    # the map's factor on A's leading eigenvector: Rayleigh quotient with A's left vector
    i0 = order[0]
    Wl = np.linalg.inv(V)
    u, v = Wl[i0], V[:, i0]
    print("   D's factor on A's leading mode (left-right quotient u D v / u v): %.4g%+.4gi, |.| = %.4g"
          % ((u @ D @ v / (u @ v)).real, (u @ D @ v / (u @ v)).imag, abs(u @ D @ v / (u @ v))))

# (d): the departure of K = 256 from K = 64 at t = 5/64 yr in A's eigenbasis
d = np.concatenate([P["K256_4_" + f] - P["K64_1_" + f] for f in FIELDS])
c = np.linalg.solve(V, d)
du = (V[:, pos] @ c[pos]).real
print("== departure K256 - K64 at t = 0.0781 yr, split by A's eigenbasis (Re > 0 part):")
for f, name in enumerate(FIELDS):
    sl = slice(f * n, (f + 1) * n)
    print("   %s: |d| %.4g, |d along Re>0 modes| %.4g, |rest| %.4g; d's top node %d, "
          "its Re>0 part there %.4g of %.4g" % (name, np.linalg.norm(d[sl]), np.linalg.norm(du[sl]),
          np.linalg.norm(d[sl] - du[sl]), int(np.argmax(np.abs(d[sl]))),
          du[sl][np.argmax(np.abs(d[sl]))], d[sl][np.argmax(np.abs(d[sl]))]))
