"""
The confluence matrix (docs/analysis-confluence-flow/matrix.py: 64
combinations of regimes, ratios 1:1 and 4:1, nodes 1,000 / 100 / 10 m, two
starts each), solved
  - with junction="energy" (the default), floor+fit and defaults, scored
    against the energy-rule reference: item 1, to be compared with
    docs/analysis-confluence-flow/matrix_results.csv;
  - with junction="level", floor+fit, scored against the stage-rule
    reference (equal water surface at the junction) and, from the same
    solve, against the energy-rule reference.
Both references are confluence_cases.network_reference (2-m nodes; NOT an
outside model). Rows go to matrix_level_results.csv as they come (a restart
skips runs already there).

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/matrix_level.py
"""
import csv
import itertools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import level_cases as LC                # noqa: E402

N = LC.N
OUT = os.path.join(LC.HERE, "matrix_level_results.csv")
FIELDS = ["case", "ratio", "dx", "opt", "rule", "ref", "reach", "okA", "okB", "dAB", "err_all",
          "where_all", "err_far", "nfar", "arrive1", "arrive2", "jumps"]
REG = ("sub", "sup", "ms", "sm")
RUNS = [("energy", "floor+fit", ("energy",)), ("energy", "defaults", ("energy",)),
        ("level", "floor+fit", ("stage", "energy"))]

print(__doc__)
print("Provenance:", N.provenance(), flush=True)
done = set()
if os.path.exists(OUT):
    with open(OUT) as f:
        for r in csv.DictReader(f):
            done.add((r["case"], r["dx"], r["opt"], r["rule"]))
new = not os.path.exists(OUT)
with open(OUT, "a", newline="") as f:
    w = csv.DictWriter(f, FIELDS)
    if new:
        w.writeheader()
    for ratio in ("1:1", "4:1"):
        for r1, r2, rm in itertools.product(REG, REG, REG):
            nc = N.NetCase(r1, r2, rm, ratio)
            refs = {k: LC.cached_reference(nc, k) for k in ("energy", "stage")}
            for rule, opt, against in RUNS:
                for dx in (1000.0, 100.0, 10.0):
                    if (nc.name, "%g" % dx, opt, rule) in done:
                        continue
                    t0 = time.time()
                    scored, _ = LC.score(nc, dx, N.OPTIONS[opt], {k: refs[k] for k in against}, rule)
                    for refname, rows in scored.items():
                        ref = refs[refname]
                        for r in rows:
                            k = r["reach"]
                            w.writerow(dict(case=nc.name, ratio=ratio, dx="%g" % dx, opt=opt,
                                            rule=rule, ref=refname, reach=k, okA=r["okA"],
                                            okB=r["okB"], dAB="%.3e" % r["dAB"],
                                            err_all="%.4e" % r["err_all"],
                                            where_all="%g" % r["where_all"],
                                            err_far="%.4e" % r["err_far"], nfar=r["nfar"],
                                            arrive1=bool(ref["arrive"][0]),
                                            arrive2=bool(ref["arrive"][1]),
                                            jumps=" ".join("%g" % v for v in ref["%d_jumps" % k])))
                    f.flush()
                    print(nc.name, rule, opt, dx, "%.1f s" % (time.time() - t0), flush=True)
