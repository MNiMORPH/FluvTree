"""
The two forms of the hydraulics (``hydraulics_form`` "plain" and "scaled") where
every node has discharge: the same solve made in each, from the same state.

Groups (each a solve as the suite makes it):
  fixed    the 36 fixed-channel cases (tests/mixed_regime_cases.py) on nodes
           1,000, 100 and 10 m apart; the flow alone (``_flow_only``, tol 1e-9 m,
           200 iterations) from the solver's start, with the suite's settings
           (tests/test_fixed_channel_flow.py): ``_energy_floor`` 0.1,
           ``_friction_fit`` 10/3, ``_outlet_fit`` True; plain floodplain
  floodpl  the 7 over-bank cases (F_) under the floodplain forms "rough"
           (Manning's n 0.06) and "debord", 1,000, 100 and 10 m, same settings
  Y        the confluence harness (docs/analysis-confluence-flow/confluence_cases.py):
           regimes (t1, t2, trunk, ratio) as listed, 100 and 10 m, options
           "floor+fit", junction "energy" (the harness's) and "level"
  mobile   three mobile-bed runs (docs/analysis-scaled-depth/mobile_runs.py:
           gravel x2 supply 20 steps of 50 yr; sand x2 supply 20 steps of 5 yr;
           sand Y x2 supply 10 steps of 25 yr), each built with the option

Columns
  conv     whether each form converged (plain/scaled)
  it       Newton iterations, plain/scaled (flow alone: Jacobians formed less
           one; mobile: sum over steps of the last part's iterations)
  parts    mobile only: parts summed over the steps, plain/scaled
  depth, thalweg, floodplain, width
           largest |scaled - plain| / max|plain| over the nodes (thalweg and
           floodplain over max|plain| of that field; mobile only for the three
           bed fields)

    PYTHONPATH=src:tests python docs/analysis-scaled-depth/agreement_check.py [group ...]
"""
import os
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-confluence-flow"))
import mixed_regime_cases as C                        # noqa: E402
import confluence_cases as N                          # noqa: E402
from fluvtree.solvers import evolving_channel as ec   # noqa: E402

warnings.simplefilter("ignore")
SETTINGS = dict(_energy_floor=0.1, _friction_fit=10.0 / 3.0, _outlet_fit=True)


def rel(a, b):
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


def flow_pair(make, extra=None):
    """The flow-only solve in each form from one start; returns, per form,
    (depth, converged, iterations)."""
    out = {}
    for form in ("plain", "scaled"):
        s = make()
        for k, v in dict(SETTINGS, **(extra or {})).items():
            setattr(s, k, v)
        s.hydraulics_form = form
        count = [0]
        inner = s._energy_rows

        def counted(*a, **k):
            if k.get("partials") or (len(a) > 4 and a[4]):
                count[0] += 1
            return inner(*a, **k)
        s._energy_rows = counted
        h, ok = s._flow_only(tol=1e-9, max_iter=200)
        out[form] = (h, ok, count[0] - 1)
    return out


def line(tag, r):
    (hp, okp, ip), (hs, oks, is_) = r["plain"], r["scaled"]
    d = rel(hs, hp)
    print("  %-40s conv %s/%s  it %3d/%3d  depth %.2e" % (tag, "yN"[not okp], "yN"[not oks],
                                                        ip, is_, d))
    return d


def fixed():
    print("fixed: 36 cases x 3 spacings, plain floodplain")
    worst = 0.0
    for name in C.CASES:
        for dx in (1000.0, 100.0, 10.0):
            r = flow_pair(lambda: C.solver(C.CASES[name], dx)[0])
            worst = max(worst, line("%s dx %g" % (name, dx), r))
    print("fixed: largest relative depth difference %.3e\n" % worst)


def floodplain():
    print("floodpl: 7 over-bank cases x 2 forms x 3 spacings")
    worst = 0.0
    for form in ("rough", "debord"):
        for name in [n for n in C.CASES if n.startswith("F_")]:
            for dx in (1000.0, 100.0, 10.0):
                r = flow_pair(lambda: C.solver(C.CASES[name], dx, form)[0])
                worst = max(worst, line("%s %s dx %g" % (form, name, dx), r))
    print("floodpl: largest relative depth difference %.3e\n" % worst)


Y_CASES = [("sub", "sub", "sub", "1:1"), ("sub", "sub", "sub", "4:1"),
           ("sup", "sup", "sup", "4:1"), ("sub", "sup", "sub", "1:1"),
           ("sub", "sub", "sup", "4:1"), ("ms", "sm", "sub", "1:1"),
           ("sm", "ms", "sup", "4:1")]


def confluence():
    print("Y: confluence harness, floor+fit, junction energy and level")
    worst = 0.0
    for c in Y_CASES:
        nc = N.NetCase(*c)
        for dx in (100.0, 10.0):
            for junction in ("energy", "level"):
                def make():
                    s = N.solver(nc, dx)[0]
                    s.junction = junction
                    return s
                r = flow_pair(make)
                worst = max(worst, line("%s dx %g %s" % (nc.name, dx, junction), r))
    print("Y: largest relative depth difference %.3e\n" % worst)


def mobile():
    import test_evolving_channel as E
    import test_dynamic_against_base as D
    import test_dynamic_confluence as Yc
    print("mobile: three runs built with each form")

    def runs(form):
        yield "gravel", ec.EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST,
                                                 hydraulics_form=form), 20, 50 * E.YR
        r = D.RIVERS["sand"]
        yield "sand", ec.EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                               k_w=D.k_w_for_widening_time(r, 0.07),
                                               hydraulics_form=form), 20, 5 * D.YR
        yield "Y", ec.EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                            k_w=Yc._k_w(0.07), hydraulics_form=form), 10, 25 * D.YR
    res = {}
    for form in ("plain", "scaled"):
        for name, s, nt, dt in runs(form):
            t0, it, parts = time.time(), 0, 0
            for _ in range(nt):
                s.evolve(1, dt)
                it += s.last_iterations
                parts += s.last_substeps
            res[(form, name)] = (s.z_t.copy(), s.z_f.copy(), s.b.copy(), s.h.copy(), it, parts,
                                 time.time() - t0)
    for name in ("gravel", "sand", "Y"):
        p, q = res[("plain", name)], res[("scaled", name)]
        print("  %-7s it %4d/%4d  parts %3d/%3d  sec %6.1f/%6.1f  depth %.2e  thalweg %.2e"
              "  floodplain %.2e  width %.2e" % (name, p[4], q[4], p[5], q[5], p[6], q[6],
                                                 rel(q[3], p[3]), rel(q[0], p[0]),
                                                 rel(q[1], p[1]), rel(q[2], p[2])))


if __name__ == "__main__":
    print(__doc__)
    groups = sys.argv[1:] or ["fixed", "floodpl", "Y", "mobile"]
    t0 = time.time()
    for g in groups:
        {"fixed": fixed, "floodpl": floodplain, "Y": confluence, "mobile": mobile}[g]()
    print("time %.0f s" % (time.time() - t0))
