"""
The seven floodplain cases (F_) of tests/mixed_regime_cases.py under the
floodplain's four forms (FLOODPLAINS: plain; rough, Manning's n 0.06 against
the channel's 0.0303; debord; rough_debord. No relief), on nodes 1,000, 100
and 10 m apart: the flow-only solve of the evolving-channel solver with
`_energy_floor = 0.1`, `_friction_fit = 10/3`, `_outlet_fit = True`.

Reference: tests/golden/mixed_regime_reference.npz (plain) and
floodplain_reference.npz (the others): the method of HEC-RAS for mixed flow on
2-m nodes with each form's section; not an outside model.

Columns
  conv   whether Newton converged from the normal depths and from 1.3 times them
  a-b    largest difference of depth between the two answers [m]
  max    largest |h - h_ref| / h_ref over all nodes
  far    the same over nodes more than 500 m from every change of the case
         and every jump of the reference (- where no node is that far)
Run: PYTHONPATH=src:tests python docs/analysis-fixed-channel/floodplain_forms.py
"""
import os
import warnings

import numpy as np

import mixed_regime_cases as C

G = os.path.join(os.path.dirname(C.__file__), "golden")
with np.load(os.path.join(G, "mixed_regime_reference.npz")) as f:
    PLAIN = {k: f[k] for k in f.files}
with np.load(os.path.join(G, "floodplain_reference.npz")) as f:
    OTHER = {k: f[k] for k in f.files}


def ref_of(form, name):
    if form == "plain":
        return PLAIN["x"], PLAIN["depth_" + name], PLAIN["jumps_" + name]
    key = "_%s_%s" % (form, name)
    return OTHER["x"], OTHER["depth" + key], OTHER["jumps" + key]


def score(form, name, dx, floor=0.1, fit=10.0 / 3.0):
    case = C.CASES[name]
    s, x = C.solver(case, dx, form)
    xr, hr, jumps = ref_of(form, name)
    ref = hr[np.searchsorted(xr, x)]
    far = np.ones(x.size, bool)
    for xm in list(case.marks) + list(jumps):
        far &= np.abs(x - xm) > 500.0
    s._energy_floor, s._friction_fit, s._outlet_fit = floor, fit, True
    start, out = s.h.copy(), []
    for fac in (1.0, 1.3):
        s.h = fac * start
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    (ha, oka), (hb, okb) = out
    err = np.abs(ha - ref) / ref
    return oka, okb, float(np.max(np.abs(ha - hb))), float(err.max()), \
        float(err[far].max()) if far.any() else np.nan


if __name__ == "__main__":
    print(__doc__)
    worst = {}
    for form in C.FLOODPLAINS:
        for name in [n for n in C.CASES if n.startswith("F_")]:
            for dx in (1000.0, 100.0, 10.0):
                oka, okb, ab, mx, far = score(form, name, dx)
                print("%-12s %-18s dx %5g conv %s%s  a-b %.1e  max %.4f  far %s"
                      % (form, name, dx, "yN"[not oka], "yN"[not okb], ab, mx,
                         "%.4f" % far if np.isfinite(far) else "-"))
                e = far if np.isfinite(far) else mx
                w = worst.setdefault((form, dx), [0, 0.0, 0.0])
                w[0] += bool(oka and okb and ab < 1e-6); w[1] = max(w[1], e); w[2] = max(w[2], mx)
    print("\nSummary: of 7 cases, those with one answer from both starts; largest far (or max) error; largest max error")
    for (form, dx), (n, e, m) in worst.items():
        print("  %-12s dx %5g  one answer %d   far %.4f   max %.4f" % (form, dx, n, e, m))
