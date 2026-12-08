"""Run case E's first 0.3125 yr as K = 64 (4 parts) and K = 256 (16 parts) via evolve,
save states after each part, print where they part; and check that the one-part map of
common.part reproduces evolve's part."""
import time
import numpy as np
from common import case_e, state, part, YR, S_R, T, HERE
import os

out = {}
for K, nparts in ((64, 4), (256, 16)):
    s = case_e()
    sts = [state(s)]
    t0 = time.perf_counter()
    for k in range(nparts):
        s.evolve(1, 5 * YR / K)
        sts.append(state(s))
        print("  K=%d evolve %d: %d substeps, lengths [yr] %s" % (K, k, s.last_substeps, np.round(np.array(s.last_substep_lengths) / YR, 6)))
    print("K=%d: %d parts in %.1f s, n = %d" % (K, nparts, time.perf_counter() - t0, s._n))
    out[K] = sts
np.savez(os.path.join(HERE, "out", "probe_states.npz"),
         **{"K%d_%d_%s" % (K, i, f): st[f] for K in out for i, st in enumerate(out[K]) for f in st})
H0 = out[64][0]["z_f"] - out[64][0]["z_t"]
print("start: H min %.4g max %.4g; stripped H %.4g-%.4g" % (H0.min(), H0.max(), H0[31:62].min(), H0[31:62].max()))
for i in range(1, 5):
    a, c = out[64][i], out[256][4 * i]
    for f in ("z_t", "z_f", "b"):
        d = c[f] - a[f]
        j = int(np.argmax(np.abs(d)))
        print("t = %.4f yr  %s: max|K256 - K64| = %.4g at node %d" % (i * 5 / 64, f, abs(d[j]), j))
    H = c["z_f"] - c["z_t"]
    print("   K256 H min %.4g (node %d)" % (H.min(), int(np.argmin(H))))
# the one-part map against evolve's part
s = case_e()
st1 = out[256][1]
zt, zf, b, h, ok, norm = part(s, st1, 5 * YR / 256, tol=1e-6)
print("part() from K256 state 1 vs evolve's state 2: max|dz_t| %.3g, |dz_f| %.3g, |db| %.3g, ok %s"
      % (np.abs(zt - out[256][2]["z_t"]).max(), np.abs(zf - out[256][2]["z_f"]).max(),
         np.abs(b - out[256][2]["b"]).max(), ok))
