"""The default tier's flow cases (tests/test_fixed_channel_flow.py::test_flow_converges_to_the_reference:
the 36 cases of mixed_regime_cases.py on 1000, 100 and 10 m nodes, floor 0.1, the fitted weight 10/3,
the default length "section"), from both starts. Saves every depth to flow_cases_<tag>.npz; prints the
wall time.  python flow_cases.py <tag>     (8 worker processes)
Compare two tags:  python flow_cases.py --compare <tagA> <tagB>"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np


def one(arg):
    import test_fixed_channel_flow as F
    name, dx = arg
    out, ref, far = F.solve(name, dx, F.FLOOR, F.FIT)
    return "%s-%g" % (name, dx), out


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        a = np.load(os.path.join(here, "flow_cases_%s.npz" % sys.argv[2]))
        b = np.load(os.path.join(here, "flow_cases_%s.npz" % sys.argv[3]))
        assert sorted(a.files) == sorted(b.files)
        worst, same = 0.0, 0
        for k in a.files:
            d = np.max(np.abs(a[k].astype(float) - b[k].astype(float))) if a[k].size else 0.0
            same += np.array_equal(a[k], b[k])
            if d > worst:
                worst, wk = d, k
        print("%d arrays, %d bit-identical; max |dh| = %.3e m%s" % (len(a.files), same, worst,
              (" (%s)" % wk) if worst > 0 else ""))
        sys.exit()
    import mixed_regime_cases as C
    from multiprocessing import Pool
    tag = sys.argv[1]
    args = [(n, dx) for n in C.CASES for dx in (1000.0, 100.0, 10.0)]
    t0 = time.perf_counter()
    with Pool(8) as p:
        res = p.map(one, args, chunksize=1)
    t = time.perf_counter() - t0
    save = {}
    for key, out in res:
        for i, (h, ok) in enumerate(out):
            save["%s|start%d|h" % (key, i)] = h
            save["%s|start%d|ok" % (key, i)] = np.array(ok)
    np.savez(os.path.join(here, "flow_cases_%s.npz" % tag), **save)
    print("%s: %d solves in %.1f s (8 processes)" % (tag, 2 * len(args), t))
