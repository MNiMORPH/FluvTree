"""
Item 3: where the two tributaries are identical and the trunk has their
combined width and discharge (the confluence harness's validation, 1:1:
100 m3/s in 100 m each, trunk 200 m3/s in 200 m; depth for radius, in bank),
the level rule must be the energy rule (one unit discharge everywhere), and
the network the single reach of the same bed (validate.py's case).

Per combination of validate.py, both option sets, nodes 1,000 / 100 / 10 m:
largest |h(level) - h(energy)| over all nodes [m] from start A (normal
depth), whether each converged; largest |h(level) - h(single reach)| [m];
and at the solution of the energy rule, the largest |residual| of the level
rule's rows [m] (the two rows evaluated at the same depths).

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/reduce.py
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import level_cases as LC                # noqa: E402

N = LC.N
sys.path.insert(0, os.path.join(LC.HERE, "..", "analysis-confluence-flow"))
import mixed_regime_cases as C          # noqa: E402
import importlib.util                   # noqa: E402

# validate.py runs on import; take its single_case alone
spec = importlib.util.spec_from_file_location(
    "v", os.path.join(LC.HERE, "..", "analysis-confluence-flow", "validate.py"))
src = open(spec.origin).read()
ns = {}
exec(src[src.index("def single_case"):src.index("print(__doc__)")],
     dict(C=C, N=N, np=np), ns)
single_case = ns["single_case"]

print(__doc__)
print("Provenance:", N.provenance())
COMBOS = [("sub", "sub", "sub"), ("sup", "sup", "sup"), ("sub", "sub", "sup"),
          ("sup", "sup", "sub"), ("ms", "ms", "sm"), ("sm", "sm", "ms")]
worst = dict(le=0.0, ls=0.0, res=0.0)
for combo in COMBOS:
    nc = N.NetCase(*combo, ratio="1:1")
    case = single_case(nc)
    for opt in ("floor+fit", "defaults"):
        for dx in (1000.0, 100.0, 10.0):
            se, xs = LC.solver(nc, dx, "energy")
            (he, oke), _ = N.solve(se, N.OPTIONS[opt])
            sl, _ = LC.solver(nc, dx, "level")
            (hl, okl), _ = N.solve(sl, N.OPTIONS[opt])
            s1, x1 = C.solver(case, dx)
            for k, v in N.OPTIONS[opt].items():
                setattr(s1, k, v)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                h1, ok1 = s1._flow_only(tol=1e-9, max_iter=200)
                for k, v in N.OPTIONS[opt].items():
                    setattr(sl, k, v)
                G = sl._energy_rows(sl.z_t, sl.z_f, he, sl.b)[0]
            nt = xs[0].size
            single = np.concatenate([h1[:nt], h1[:nt], h1[nt:]])
            le, ls = float(np.max(np.abs(hl - he))), float(np.max(np.abs(hl - single)))
            res = float(np.max(np.abs(G)))
            if oke and okl:
                worst["le"] = max(worst["le"], le)
                worst["res"] = max(worst["res"], res)
            if okl and ok1:
                worst["ls"] = max(worst["ls"], ls)
            print("%-16s %-9s dx %5g: |level - energy| %.2e  |level - single| %.2e  level rows at "
                  "the energy solution %.2e  converged level %s energy %s single %s"
                  % (nc.name, opt, dx, le, ls, res, okl, oke, ok1), flush=True)
print("Where both converged: largest |level - energy| %.2e m, |level - single| %.2e m, "
      "level rows at the energy solution %.2e m" % (worst["le"], worst["ls"], worst["res"]))
