"""
The matrix: every combination of regimes (tributary 1, tributary 2, trunk each
one of sub, sup, ms, sm: 64), at discharge ratios 1:1 and 4:1, on nodes 1,000,
100 and 10 m apart, with the floor and fitted weight (``_energy_floor = 0.1``,
``_friction_fit = 10/3``, ``_outlet_fit = True``) and with the solver's
defaults. Each run's rows are appended to matrix_results.csv as they come
(a restart skips runs already there).

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/matrix.py
"""
import csv
import itertools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

OUT = os.path.join(N.HERE, "matrix_results.csv")
FIELDS = ["case", "ratio", "dx", "opt", "reach", "okA", "okB", "dAB", "err_all", "where_all",
          "err_far", "nfar", "arrive1", "arrive2", "jumps"]
REG = ("sub", "sup", "ms", "sm")

print("Provenance:", N.provenance(), flush=True)
done = set()
if os.path.exists(OUT):
    with open(OUT) as f:
        for r in csv.DictReader(f):
            done.add((r["case"], r["dx"], r["opt"]))
new = not os.path.exists(OUT)
with open(OUT, "a", newline="") as f:
    w = csv.DictWriter(f, FIELDS)
    if new:
        w.writeheader()
    for ratio in ("1:1", "4:1"):
        for r1, r2, rm in itertools.product(REG, REG, REG):
            nc = N.NetCase(r1, r2, rm, ratio)
            ref = N.cached_reference(nc)
            for opt in ("floor+fit", "defaults"):
                for dx in (1000.0, 100.0, 10.0):
                    if (nc.name, "%g" % dx, opt) in done:
                        continue
                    t0 = time.time()
                    rows, _ = N.score(nc, dx, N.OPTIONS[opt], ref)
                    for r in rows:
                        k = r["reach"]
                        w.writerow(dict(case=nc.name, ratio=ratio, dx="%g" % dx, opt=opt, reach=k,
                                        okA=r["okA"], okB=r["okB"], dAB="%.3e" % r["dAB"],
                                        err_all="%.4e" % r["err_all"], where_all="%g" % r["where_all"],
                                        err_far="%.4e" % r["err_far"], nfar=r["nfar"],
                                        arrive1=bool(ref["arrive"][0]), arrive2=bool(ref["arrive"][1]),
                                        jumps=" ".join("%g" % v for v in ref["%d_jumps" % k])))
                    f.flush()
                    print(nc.name, opt, dx, "%.1f s" % (time.time() - t0), flush=True)
