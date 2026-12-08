"""
The floor's table and drop of the solver as it stands against those of a
given commit (default 6b1a714, before this branch's changes), on the states of
table_check.py (six solvers, fit 10/3 and none, plain and scaled, at the start
and moved by 1e-7), and the time of one build of each (median of 5) [ms].
The old methods are taken from `git show <commit>:src/.../evolving_channel.py`
and bound to the same solver.
Printed per state: whether edges, E, D, unstable and the drop at three depths
are equal to the bit, the largest difference of D [m], and the times.
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/table_vs_commit.py [commit]
"""
import importlib.util, os, subprocess, sys, tempfile, types, warnings
import numpy as np
import table_check as T

warnings.simplefilter("ignore")
commit = sys.argv[1] if __name__ == "__main__" and len(sys.argv) > 1 else "6b1a714"
root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
src = subprocess.run(["git", "show", commit + ":src/fluvtree/solvers/evolving_channel.py"], cwd=root,
                     capture_output=True, text=True, check=True).stdout
path = os.path.join(tempfile.mkdtemp(), "old_evolving_channel.py")
open(path, "w").write(src)
spec = importlib.util.spec_from_file_location("old_evolving_channel", path)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
OLD = old.EvolvingChannelSolver


def bind(s, cls):
    for k in ("_floor_table", "_floor_drop"):
        setattr(s, k, types.MethodType(getattr(cls, k), s))
    s._floor_key = None


if __name__ == "__main__":
    print(__doc__)
    print("commit", commit)
    print("%-13s %-5s %-6s %-6s %6s %6s %9s %7s %7s" % ("solver", "fit", "form", "state", "table", "drop",
                                                        "D_diff", "t_old", "t_new"))
    bad = 0
    for fit in (10.0 / 3.0, None):
        for form in ("plain", "scaled"):
            for name, s in T.solvers(fit, form):
                H, b, h = np.maximum(s.z_f - s.z_t, 0.0), s.b.copy(), s.h.copy()
                new_cls = type(s)
                for state, (Hs, bs) in (("start", (H, b)), ("moved", (H * (1 + 1e-7), b * (1 + 1e-7)))):
                    out = {}
                    for lab, cls in (("old", OLD), ("new", new_cls)):
                        bind(s, cls)
                        t = s._floor_table(Hs, bs, 0.1)
                        d = [s._floor_drop(h * f, s._floor_raw(h * f, Hs, bs)[0], Hs, bs, 0.1)[0]
                             for f in (1.0, 1.3, 0.7)]
                        ms = T.timed(lambda: (setattr(s, "_floor_key", None), s._floor_table(Hs, bs, 0.1)))
                        out[lab] = (t, d, ms)
                    (t0, d0, m0), (t1, d1, m1) = out["old"], out["new"]
                    same = all(np.array_equal(t0[k], t1[k]) for k in ("edges", "E", "D", "unstable"))
                    dsame = all(np.array_equal(a, c) for a, c in zip(d0, d1))
                    dd = float(np.max(np.abs(t0["D"] - t1["D"]))) if t0["D"].shape == t1["D"].shape else np.inf
                    bad += int(not (same and dsame))
                    print("%-13s %-5s %-6s %-6s %6s %6s %9.1e %7.1f %7.1f" % (
                        name, fit and "10/3", form, state, same, dsame, dd, m0, m1), flush=True)
    print("states not equal to the bit: %d" % bad)
