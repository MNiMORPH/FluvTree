"""Step 1, the diagnostic (no change of results). 0.1 yr reached in N equal steps (N = 1, 4, 20, 50, 100, 200)
on the light Y (divided with the fitted weight, "exact"; two flows modal) and the lone 5- and 8-node
bankfull fills at +0.1 and +0.3 m (docs/analysis-bed-odd-even/reach.py) under the same two methods.
For every converged part (instrument.py): per node the channel bed's change dz, dz / h0, and the bed
Courant number Cr = c_b dt / dx from the solver's own Jacobian; per run the largest of each over all
parts and nodes, the least eigenvalue of C, and the error: max |dz(0.1 yr) - dz of N = 200| over the
nodes reported (Y: creek nodes 5-9; fills: all), flips (sign changes of successive differences of
dz, each > 1 mm). Records per run in results/<case>_<method>_<N>.npz; per-part tables for N = 1 and 4
in diag_parts_output.txt.
Run: python diag_parts.py   (8 processes)
"""
import os, sys, pickle, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import instrument as I
np.set_printoptions(precision=4, suppress=True, linewidth=220)
CASES = ["Y", (5, 0.1), (5, 0.3), (8, 0.1), (8, 0.3)]
METHODS = ["exact", "modal"]
NS = [1, 4, 20, 50, 100, 200]
OUT = os.path.join(HERE, "results")


def tag(name, method, N):
    nm = "Y" if name == "Y" else "%dn%+.1f" % name
    return "%s_%s_%d" % (nm, method, N)


def job(args):
    name, method, N = args
    path = os.path.join(OUT, tag(name, method, N) + ".pkl")
    if os.path.exists(path):                       # done before (a restart skips it)
        with open(path, "rb") as f:
            return pickle.load(f)
    try:
        o = I.run(name, method, N)
        o.pop("s")
        o["error"] = None
    except Exception as e:
        o = dict(error=str(e)[:200])
    o.update(name=name, method=method, N=N)
    with open(path, "wb") as f:
        pickle.dump(o, f)
    return o


def stats(o):
    k = o["k"]
    ok = [r for r in o["rec"] if r["ok"]]
    return dict(parts=len(ok), failed=len(o["rec"]) - len(ok),
                dz=max(np.max(np.abs(r["dz"][k])) for r in ok),
                r=max(np.max(np.abs(r["r"][k])) for r in ok),
                crmax=max(np.max(r["Cr"][k]) for r in ok),
                crmin=min(np.min(r["Cr"][k]) for r in ok),
                eig=min(r["eig_min"] for r in ok))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    jobs = [(c, m, N) for N in NS[::-1] for c in CASES for m in METHODS]
    with Pool(8) as p:
        res = p.map(job, jobs, chunksize=1)
    R = {(o["name"], o["method"], o["N"]): o for o in res}
    lines = [__doc__]
    lines.append("case      method  N    parts fail  err_max  flips  max|dz|  max|dz/h0|  Cr_max  Cr_min  eig_min  time")
    for c in CASES:
        for m in METHODS:
            ref = R[(c, m, 200)]
            for N in NS:
                o = R[(c, m, N)]
                if o["error"]:
                    lines.append("%-9s %-6s %4d  FAILED %s" % (c, m, N, o["error"][:80]))
                    continue
                st = stats(o)
                err = np.max(np.abs(o["dz"] - ref["dz"])) if not ref["error"] else np.nan
                lines.append("%-9s %-6s %4d  %5d %4d  %7.4f  %5d  %7.4f  %9.4f  %6.3f  %6.3f  %7.3f  %5.1f" % (
                    c, m, N, st["parts"], st["failed"], err, I.flips(o["dz"]), st["dz"], st["r"],
                    st["crmax"], st["crmin"], st["eig"], o["time"]))
    lines.append("\nPer part, N = 1 and 4 (the converged parts; nodes reported):")
    for c in CASES:
        for m in METHODS:
            for N in (1, 4):
                o = R[(c, m, N)]
                if o["error"]:
                    continue
                k = o["k"]
                lines.append("%s %s N=%d  dz(0.1 yr) %s  ref %s" % (c, m, N, o["dz"], R[(c, m, 200)]["dz"]))
                for r in o["rec"]:
                    if not r["ok"]:
                        lines.append("   %.5f yr  failed" % (r["dt"] / I.YR))
                        continue
                    lines.append("   %.5f yr  dz %s" % (r["dt"] / I.YR, r["dz"][k]))
                    lines.append("              dz/h0 %s" % r["r"][k])
                    lines.append("              Cr    %s  eig_min %.3f" % (r["Cr"][k], r["eig_min"]))
    with open(os.path.join(HERE, "diag_parts_output.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines[:80]))
