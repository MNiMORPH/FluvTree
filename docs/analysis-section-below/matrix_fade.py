"""
The confluence matrix (docs/analysis-confluence-flow/matrix.py: 64
combinations of regimes, ratios 1:1 and 4:1, nodes 1,000 / 100 / 10 m, two
starts each) with junction="level", floor + fit (stability_floor 0.1,
friction_fit 10/3, _outlet_fit), scored against the stage-rule reference and
the energy-rule reference (confluence_cases.network_reference, 2-m nodes;
NOT an outside model; the stage rule holds the tributary's section at the
junction at no less than its critical depth, see ref_checks_fade.py).
Run once on the solver before this work (a copy of commit 6b1a714, label
"before") and once on this branch (label "after", froude_fade_width 0, the
default). Rows go to matrix_<label>.csv as they come (a restart skips runs
already there). Columns: case, ratio, dx [m], ref, reach (0, 1 tributaries;
2 trunk), okA/okB (converged from normal depth / 1.3 times it), dAB
(largest |h_A - h_B| [m]), err_all / err_far (largest relative depth error
over all nodes / nodes more than 500 m from the junction, slope breaks and
the reference's jumps), where_all (x of err_all [m]), h_t / h_ref_t (depth
of the reach's last node, solver and reference [m]; trunk: first node).

Run: PYTHONPATH=src:tests python docs/analysis-section-below/matrix_fade.py <label>
"""
import csv
import itertools
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-junction-level"))
import level_cases as LC                # noqa: E402
N = LC.N
import numpy as np                      # noqa: E402

label = sys.argv[1]
OUT = os.path.join(HERE, "matrix_%s.csv" % label)
FIELDS = ["case", "ratio", "dx", "ref", "reach", "okA", "okB", "dAB", "err_all", "where_all",
          "err_far", "h_t", "h_ref_t"]
REG = ("sub", "sup", "ms", "sm")
print(__doc__)
print("label", label, "Provenance:", N.provenance(), flush=True)
done = set()
if os.path.exists(OUT):
    with open(OUT) as f:
        done = {(r["case"], r["dx"]) for r in csv.DictReader(f)}
new = not os.path.exists(OUT)
with open(OUT, "a", newline="") as f:
    w = csv.DictWriter(f, FIELDS)
    if new:
        w.writeheader()
    for ratio in ("1:1", "4:1"):
        for r1, r2, rm in itertools.product(REG, REG, REG):
            nc = N.NetCase(r1, r2, rm, ratio)
            refs = {k: LC.cached_reference(nc, k) for k in ("stage", "energy")}
            for dx in (1000.0, 100.0, 10.0):
                if (nc.name, "%g" % dx) in done:
                    continue
                t0 = time.time()
                scored, (ha, hb, xs, s) = LC.score(nc, dx, N.OPTIONS["floor+fit"], refs, "level")
                ends = [xs[0].size - 1, 2 * xs[0].size - 1, 2 * xs[0].size]
                for refname, rows in scored.items():
                    ref = refs[refname]
                    for r in rows:
                        k = r["reach"]
                        xr = ref["%d_x" % k]
                        xe = xs[k][-1] if k < 2 else xs[k][0]
                        w.writerow(dict(case=nc.name, ratio=ratio, dx="%g" % dx, ref=refname,
                                        reach=k, okA=r["okA"], okB=r["okB"], dAB="%.3e" % r["dAB"],
                                        err_all="%.4e" % r["err_all"], where_all="%g" % r["where_all"],
                                        err_far="%.4e" % r["err_far"], h_t="%.6f" % ha[ends[k]],
                                        h_ref_t="%.6f" % ref["%d_h" % k][np.argmin(np.abs(xr - xe))]))
                f.flush()
                print(nc.name, dx, "%.1f s" % (time.time() - t0), flush=True)
