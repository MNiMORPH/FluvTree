"""
The fixed-channel suite (tests/mixed_regime_cases.py; width mode "fixed"; the 36
cases on nodes 1,000, 100 and 10 m apart) solved six ways: the divided channel
with its floor (mu 0.1), two flows without a floor, and two flows with the floor
per part (mu 0.1), each with the fitted friction weight (kappa 10/3, the suite's)
and without it (the weight 1/2). As tests/test_fixed_channel_flow.py solves
them: ``_flow_only`` from the solver's start and from 1.3 times it, the reach to
base level fitted as the others (``_outlet_fit``). Converged: both starts
converge and agree to 1e-6 m. Errors: the largest relative difference of depth
from the reference (golden/mixed_regime_reference.npz, HEC-RAS's method for
mixed flow on 2-m nodes), "far" more than 500 m from every change and jump of
the reference, and over all nodes. Appends one row per case, spacing and
method to fixed_channel.tsv as it goes (resumes: rows already there are skipped).
Run: PYTHONPATH=../../src:../../tests python fixed_channel.py
"""
import os
import sys
import time
import warnings

import numpy as np

warnings.simplefilter("ignore")
import mixed_regime_cases as C

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fixed_channel.tsv")
with np.load(os.path.join(HERE, "..", "..", "tests", "golden", "mixed_regime_reference.npz")) as f:
    REF = {k: f[k] for k in f.files}
METHODS = (("divided_floor", "divided", 0.1), ("two_nofloor", "two", None), ("two_floor", "two", 0.1))
FITS = (("fit", 10.0 / 3.0), ("nofit", None))
done = set()
if os.path.exists(OUT):
    for line in open(OUT):
        if not line.startswith("case"):
            done.add(tuple(line.split("\t")[:4]))
else:
    with open(OUT, "w") as f:
        f.write("case\tdx\tfit\tmethod\tconverged\terr_far\terr_all\tfloored_c\tfloored_f\tseconds\n")
print(__doc__)
for name in C.CASES:
    case = C.CASES[name]
    for dx in (1000.0, 100.0, 10.0):
        for fit_label, fit in FITS:
            for label, parts, floor in METHODS:
                key = (name, "%g" % dx, fit_label, label)
                if key in done:
                    continue
                s, x = C.solver(case, dx)
                ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
                far = np.ones(x.size, bool)
                for xm in list(case.marks) + list(REF["jumps_" + name]):
                    far &= np.abs(x - xm) > 500.0
                s.flow_parts = parts
                s._energy_floor, s._friction_fit = floor, fit
                s._outlet_fit = True
                start, out = s.h.copy(), []
                t = time.time()
                for factor in (1.0, 1.3):
                    s.h = factor * start
                    s._sig = None
                    try:
                        out.append(s._flow_only(tol=1e-9, max_iter=200) + (getattr(s, "_sig_trial", None),))
                    except Exception as e:
                        out.append((None, False, None))
                (ha, oka, sa), (hb, okb, _) = out
                conv = bool(oka and okb and np.max(np.abs(ha - hb)) < 1e-6)
                ef = ea = np.nan
                fc = ff = -1
                if conv:
                    err = np.abs(ha - ref) / ref
                    ea = err.max()
                    ef = err[far].max() if far.any() else ea
                    if parts == "two" and floor is not None:
                        s._floor_anchor = ha
                        p = s._parts_two(ha, sa, np.maximum(s.z_f - s.z_t, 0.0), s.b, s._Qn, s._Bn,
                                         s._floor_two())
                        fc, ff = int(p["under_c"].sum()), int(p["under_f"].sum())
                    elif floor is not None:
                        s._floor_anchor = ha
                        H = np.maximum(s.z_f - s.z_t, 0.0)
                        fc = int(s._floor_drop(ha, s._floor_raw(ha, H, s.b)[0], H, s.b, floor)[1].sum())
                row = (name, "%g" % dx, fit_label, label, str(conv), "%.4g" % ef, "%.4g" % ea, str(fc), str(ff),
                       "%.1f" % (time.time() - t))
                with open(OUT, "a") as f:
                    f.write("\t".join(row) + "\n")
                print("\t".join(row), flush=True)
