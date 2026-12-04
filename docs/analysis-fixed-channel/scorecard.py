"""
Scorecard of the flow over a fixed bed between fixed banks: every case of
tests/mixed_regime_cases.py (36: uniform at Froude 0.2 to 2, imposed levels,
changes of slope, changes of width, flow over the floodplain, a rise of
discharge), on nodes 1,000, 100 and 10 m apart, under four settings of the
evolving-channel solver's flow-only solve (`_flow_only`, width held):

    defaults   the standard step, friction weight 0.5, all of the velocity head
    fade       `_inertia_fade = (10, 1)`, or (m, F_T) from the environment: FADE=m,F_T
    fit        `_friction_fit = 10/3`
    both       the two together
FADEFIT=limit, FADEFIT=<number> or FADEFIT=floor:<mu> in the environment sets
the trial option `_fade_fit` ("limit", the number, or ("floor", mu)).

against the reference of tests/golden/mixed_regime_reference.npz (the method
of HEC-RAS for mixed flow on 2-m nodes; not an outside model).

Run from the repository root (about 1 minute on 8 processes):
    PYTHONPATH=src:tests python docs/analysis-fixed-channel/scorecard.py

Columns of each row:
    conv   whether Newton's iteration reached 1e-9 m from the solver's starting
           depths (normal depth at the local slope) and from 1.3 times them: yy, yN, Ny, NN
    a-b    largest difference between those two answers [m]
    max    largest |h - h_ref| / h_ref over the nodes (first start)
    med    median of the same
    far    largest of the same more than 500 m from every place where the case
           changes (slope, width, valley, banks, discharge) and from every jump of
           the reference; "-" where no node is that far
    >5%    share of the nodes where it exceeds 0.05
    h/hc   least and greatest reference depth over critical depth (below 1: supercritical)
The summary at the end counts, for each setting and spacing, the cases in which
both starts converge to one answer (a-b < 1e-6 m) and those in which, also,
"far" (or "max" where there is no "far") is below 0.01 and below 0.05.
"""
import os, sys, warnings
from multiprocessing import Pool
import numpy as np
import mixed_regime_cases as C

with np.load(os.path.join(os.path.dirname(C.__file__), "golden", "mixed_regime_reference.npz")) as _f:
    REF = {k: _f[k] for k in _f.files}     # read whole: the processes of the pool share it
FADE = tuple(float(v) for v in os.environ.get("FADE", "10,1").split(","))     # (m, F_T)
SETTINGS = (("defaults", None, None), ("fade", FADE, None), ("fit", None, 10.0 / 3.0),
            ("both", FADE, 10.0 / 3.0))
SPACINGS = (1000.0, 100.0, 10.0)


def score(name, dx, fade, fit):
    case = C.CASES[name]
    s, x = C.solver(case, dx)
    k = np.searchsorted(REF["x"], x)
    ref = REF["depth_" + name][k]
    far = np.ones(x.size, bool)
    for xm in list(case.marks) + list(REF["jumps_" + name]):
        far &= np.abs(x - xm) > 500.0
    s._inertia_fade, s._friction_fit = fade, fit
    s._outlet_fit = True              # the reach to base level as the others
    if os.environ.get("FADEFIT"):     # trial: the fading by cell length over backwater length
        v = os.environ["FADEFIT"]     # limit | floor:mu | number
        s._fade_fit = "limit" if v == "limit" else ("floor", float(v[6:])) if v[:6] == "floor:" \
            else float(v)
    start, out = s.h.copy(), []
    for f in (1.0, 1.3):
        s.h = f * start
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                out.append(s._flow_only(tol=1e-9, max_iter=200))
            except Exception as e:                      # reported, not hidden
                out.append((np.full(x.size, np.nan), False))
    (ha, oka), (hb, okb) = out
    err = np.abs(ha - ref) / ref
    return dict(conv=("y" if oka else "N") + ("y" if okb else "N"), ab=float(np.nanmax(np.abs(ha - hb))),
                max=float(np.nanmax(err)), med=float(np.nanmedian(err)),
                far=float(np.nanmax(err[far])) if far.any() else np.nan, share=float(np.mean(err > 0.05)))


def one(name):
    return name, {(dx, lab): score(name, dx, fade, fit) for dx in SPACINGS for lab, fade, fit in SETTINGS}


if __name__ == "__main__":
    print(__doc__)
    print("fade: m %g, F_T %g" % FADE)
    if os.environ.get("FADEFIT"):
        print("FADEFIT=%s: `_fade_fit` set in all four settings; with floor:mu the fading (m, F_T) is "
              "not used, and 'fit' and 'both' are the same solve" % os.environ["FADEFIT"])
    with Pool(8) as pool:
        res = dict(pool.map(one, list(C.CASES)))
    for name in C.CASES:
        r = REF["depth_" + name] / REF["critical_" + name]
        print("\n%s: %s. h/hc %.2f to %.2f; jumps of the reference at %s m%s"
              % (name, C.CASES[name].what, r.min(), r.max(), [float(v) for v in REF["jumps_" + name]] or "none",
                 "; specific energy with two minima" if REF["two_minima_" + name] else ""))
        for dx in SPACINGS:
            for lab, _, _ in SETTINGS:
                q = res[name][(dx, lab)]
                print("  dx %5g %-8s conv %s  a-b %.1e  max %.4f  med %.4f  far %s  >5%% %.3f"
                      % (dx, lab, q["conv"], q["ab"], q["max"], q["med"],
                         "%.4f" % q["far"] if np.isfinite(q["far"]) else "-     ", q["share"]))
    print("\nSummary: of %d cases, those with both starts converged to one answer; and of those, far (or max) < 0.01; < 0.05" % len(C.CASES))
    for dx in SPACINGS:
        for lab, _, _ in SETTINGS:
            one_answer = good1 = good5 = 0
            for name in C.CASES:
                q = res[name][(dx, lab)]
                e = q["far"] if np.isfinite(q["far"]) else q["max"]
                ok = q["conv"] == "yy" and q["ab"] < 1e-6
                one_answer += ok; good1 += ok and e < 0.01; good5 += ok and e < 0.05
            print("  dx %5g %-8s one answer %2d   < 0.01: %2d   < 0.05: %2d" % (dx, lab, one_answer, good1, good5))
