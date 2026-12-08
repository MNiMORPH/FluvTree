"""Which per-part measure predicts the error? Over every run of diag_parts.py with N < 200 (the
error is max |dz(0.1 yr) - dz of N = 200|), the largest over parts and nodes of |dz|, |dz| / h0, Cr
(max |Cr diag|) and -eig_min: the rank correlation (Spearman) of each with the error, and the least
and largest value of each among runs whose error is below 0.02 m and above 0.05 m (a measure that
separates them has every "good" value below every "bad" one).
Run: python err_vs_measure.py"""
import os, sys, pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.stats import spearmanr
from diag_parts import CASES, METHODS, NS, OUT, tag
print(__doc__)
rows = []
for c in CASES:
    for m in METHODS:
        ref = pickle.load(open(os.path.join(OUT, tag(c, m, 200) + ".pkl"), "rb"))
        for N in NS[:-1]:
            o = pickle.load(open(os.path.join(OUT, tag(c, m, N) + ".pkl"), "rb"))
            k = o["k"]
            ok = [r for r in o["rec"] if r["ok"]]
            rows.append(dict(c=c, m=m, N=N, err=np.max(np.abs(o["dz"] - ref["dz"])),
                             dz=max(np.max(np.abs(r["dz"][k])) for r in ok),
                             r=max(np.max(np.abs(r["r"][k])) for r in ok),
                             cr=max(np.max(np.abs(r["Cr"][k])) for r in ok),
                             eig=max(-r["eig_min"] for r in ok)))
err = np.array([r["err"] for r in rows])
for key, name in (("dz", "|dz| [m]"), ("r", "|dz|/h0"), ("cr", "|Cr|"), ("eig", "-eig_min")):
    v = np.array([r[key] for r in rows])
    rho = spearmanr(v, err).correlation
    good, bad = v[err < 0.02], v[err > 0.05]
    print("%-10s rho %.3f   err<0.02 (%d runs): %.4f-%.4f   err>0.05 (%d runs): %.4f-%.4f" % (
        name, rho, good.size, good.min(), good.max(), bad.size, bad.min(), bad.max()))
print("\nruns: case method N err |dz| |dz|/h0 |Cr| -eig_min")
for r in sorted(rows, key=lambda r: r["err"]):
    print("%-9s %-6s %3d  %.4f  %.4f  %.4f  %6.3f  %6.3f" % (str(r["c"]), r["m"], r["N"], r["err"], r["dz"], r["r"], r["cr"], r["eig"]))
