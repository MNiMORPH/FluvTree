"""The seven over-bank cases (F_) of tests/mixed_regime_cases.py with a floodplain
relief, plain and rough with Debord, on nodes 1,000, 100 and 10 m apart, by three
flow methods: "floor", the divided channel with the stability floor 0.1 and the
fitted weight 10/3 (solve_flow's defaults); "nofloor", the same without the floor;
"two", the two flows (no floor, fitted weight 10/3).

Reference: the method of HEC-RAS for mixed flow on 2-m nodes
(``mixed_regime_cases.reference``) with the divided section with relief
(``relief_cases.ReliefSection``, equal to the solver's own section to 2e-15); not an
outside model, and the divided channel's: the two flows are compared with it too.

Columns
  conv   whether solve_flow converged from the start's depths and from 1.3 times them
  a-b    largest difference of depth between the two answers [m]
  max    largest |h - h_ref| / h_ref over all nodes
  far    the same over nodes more than 500 m from every change of the case and
         every jump of the reference (- where none is that far)
  d0     largest |h - h_0| [m], h_0 the same method and node spacing with no relief
Arguments: floodplain form, reliefs (comma-separated). Run from the worktree root.
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import relief_cases as R                                    # noqa: E402

M = R.M
FORM = sys.argv[1] if len(sys.argv) > 1 else "plain"
RELIEFS = [float(v) for v in (sys.argv[2] if len(sys.argv) > 2 else "0,0.1,0.3").split(",")]
METHODS = {"floor": dict(parts="divided", floor=0.1), "nofloor": dict(parts="divided", floor=None),
           "two": dict(parts="two", floor=None)}


def run(name, dx, relief, method):
    m = METHODS[method]
    s, x = R.solver(M.CASES[name], dx, FORM, relief, m["parts"])
    start, out = s.h.copy(), []
    for fac in (1.0, 1.3):
        s.h = fac * start
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                out.append(s.solve_flow(stability_floor=m["floor"], friction_fit=10.0 / 3.0, store=False)["h"])
        except RuntimeError:
            out.append(None)
    return x, out


if __name__ == "__main__":
    print(__doc__)
    print("form", FORM)
    refs, base, summary = {}, {}, {}
    names = [n for n in M.CASES if n.startswith("F_")]
    for relief in RELIEFS:
        for name in names:
            refs[name] = M.reference(M.CASES[name], 2.0, R.relief_section(FORM, relief))
        for method in METHODS:
            for name in names:
                case, ref = M.CASES[name], refs[name]
                for dx in (1000.0, 100.0, 10.0):
                    x, (ha, hb) = run(name, dx, relief, method)
                    if relief == 0.0:
                        base[(method, name, dx)] = ha
                    hr = ref["h"][np.searchsorted(ref["x"], x)]
                    far = np.ones(x.size, bool)
                    for xm in list(case.marks) + list(ref["jumps"]):
                        far &= np.abs(x - xm) > 500.0
                    ok = ha is not None and hb is not None
                    ab = float(np.max(np.abs(ha - hb))) if ok else np.nan
                    e = np.abs(ha - hr) / hr if ha is not None else None
                    h0 = base.get((method, name, dx))
                    d0 = float(np.max(np.abs(ha - h0))) if (ha is not None and h0 is not None) else np.nan
                    print("relief %.2f %-8s %-18s dx %5g conv %s%s  a-b %.1e  max %s  far %s  d0 %.4f" % (
                        relief, method, name, dx, "yN"[ha is None], "yN"[hb is None], ab,
                        "%.4f" % e.max() if e is not None else "-",
                        "%.4f" % e[far].max() if (e is not None and far.any()) else "-", d0), flush=True)
                    w = summary.setdefault((relief, method, dx), [0, 0.0, 0.0])
                    w[0] += bool(ok and ab < 1e-6)
                    if e is not None:
                        w[1] = max(w[1], e[far].max() if far.any() else e.max())
                        w[2] = max(w[2], e.max())
    print("\nSummary (%s): of 7 cases, those with one answer from both starts; largest far (or max) error; "
          "largest max error" % FORM)
    for (relief, method, dx), (n, e, mx) in summary.items():
        print("  relief %.2f %-8s dx %5g  one answer %d   far %.4f   max %.4f" % (relief, method, dx, n, e, mx))
