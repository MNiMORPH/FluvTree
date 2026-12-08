"""Node 28's z_t after each 5-yr step of case E: P9 (s 0.1, ground above the bank top)
against the s = 0.05 runs of section 4 (centered shape). Run from the worktree root."""
import numpy as np, sys
D = "docs/analysis-relief-floor/out/"
runs = [("P9 s0.1 above, K1", D + "P9/E_s0.1_bd_K1_n31.npz"),
        ("E  s0.05 centered, K1", D + "E/E_s0.05_bd_K1_n31.npz"),
        ("E  s0.05 centered, K16", D + "E/E_s0.05_bd_K16_n31.npz"),
        ("E  s0.05 centered, K256", D + "E/E_s0.05_bd_K256_n31.npz")]
np.set_printoptions(linewidth=200)
for name, f in runs:
    z = np.load(f)
    print("%-24s node 28 z_t [m] after each 5-yr step: %s" % (name, " ".join("%.4f" % v for v in z["z_t"][:, 28])))
a, b = np.load(runs[0][1]), np.load(runs[1][1])
print("P9 s0.1 K1 minus E s0.05 K1, node 28 z_t:", " ".join("%+.4f" % v for v in a["z_t"][:, 28] - b["z_t"][:, 28]))
print("end max |z_t diff| over nodes P9 s0.1 K1 vs E s0.05 K1: %.4f (node %d)" % (np.abs(a["z_t"][-1]-b["z_t"][-1]).max(), np.abs(a["z_t"][-1]-b["z_t"][-1]).argmax()))
print("P9 keys:", sorted(a.files), "parts", a["parts"], "failed", a["failed"])
