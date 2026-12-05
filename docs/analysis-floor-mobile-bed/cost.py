"""
A1. The cost of the stability floor and the fitted friction weight on a
mobile bed: mobile-bed runs of the evolving-channel solver made under the
defaults and with the options on, timed and counted.

Runs (each from the same start under every set of options):
  gravel-dyn   tests/test_evolving_channel.py's gravel river (Q 100 m3/s, S0
               0.005, D 30 mm, 101 nodes 1 km apart) at twice the supply, width
               on its own law (Xi 0.1, k_w 4.88e-4), NT steps of 50 yr
  gravel-held  the same at the held width of the closure (width="fixed",
               b_engineered = closure width), Xi 0.1
  sand-dyn     tests/test_dynamic_against_base.py's sand river (Q 12,000 m3/s,
               S0 1.5e-4, 101 nodes 2 km apart) at twice the supply, width on its
               law (Xi 0.1, widening time 0.07 yr), NT steps of 5 yr
  sand-held    the same at the held width of the closure, Xi 0.1
  Y            tests/test_dynamic_confluence.py's sand Y (two tributaries of
               6,000 m3/s into a trunk), supply doubled, NT steps of 25 yr
  steep-held   tests/test_mixed_regime_flow.py's incision at Froude 1.37: gravel,
               S0 0.04, valley 5 b, supply 0.8, held width, Xi 0.1, NT steps of
               1 yr, nodes DX m apart (1,000 m: the test; 100 and 10 m: the
               floor acts)
  steep-dyn    the same with the width on its law (k_w of a widening time of
               0.07 yr)
Options: "none" (defaults), "floor" (stability_floor 0.1), "fit"
(friction_fit 10/3), "both".
Columns:
  wall     wall time of the run [s]
  table    of which inside _floor_table [s]
  share    table / wall
  builds   tables built (calls of _floor_table that did not find their key)
  calls    calls of _floor_table
  newton   Newton iterations (sum of last_iterations over all parts)
  sys      calls of _system (residual and Jacobian)
  jac      of which with the Jacobian
  b/jac    builds per call of _system with the Jacobian
  parts    parts the NT steps were taken in
  done     steps completed before an exception or the budget (BUDGET s)
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/cost.py [names...]
Environment: OPTS, the option sets to run (comma-separated; default all four);
TABLE=old binds `_floor_table` and `_floor_drop` of commit 6b1a714 (the
table built depth by depth) to each solver, for a comparison of the two in
one sitting (the column "table" then times the old one).
"""
import os, sys, time, types, warnings
import numpy as np
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc

warnings.simplefilter("ignore")
BUDGET = 600.0
OPTS = {"none": {}, "floor": dict(stability_floor=0.1), "fit": dict(friction_fit=10.0 / 3.0),
        "both": dict(stability_floor=0.1, friction_fit=10.0 / 3.0)}
if os.environ.get("OPTS"):
    OPTS = {k: OPTS[k] for k in os.environ["OPTS"].split(",")}
OLD = None
if os.environ.get("TABLE") == "old":
    import table_vs_commit as TV                   # loads the module of 6b1a714
    OLD = TV.OLD


def held(nw, c, Q, S):
    nw.set_segment_field(0, "b_engineered", np.full(nw.get_segment_field(0, "z").size,
                                                    float(c.channel_width(Q, S))))
    return nw


def steep(dx, width, opt):
    r = dict(D.RIVERS["gravel"])
    r["S0"] = 0.04
    r["X"] = np.arange(0.0, 100e3 + 1.0, dx) if dx >= 1000 else np.arange(0.0, 2000.0 + 1.0, dx)
    b = float(r["c"].channel_width(r["Q"], r["S0"]))
    r["B"] = 5.0 * b
    nw = D.net(r, 0.8)
    if width == "fixed":
        nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
        return EvolvingChannelSolver(nw, r["c"], Xi=0.1, width="fixed", **opt)
    return EvolvingChannelSolver(nw, r["c"], Xi=0.1, k_w=D.k_w_for_widening_time(r, 0.07), **opt)


def cases(opt):
    r = D.RIVERS["sand"]
    return {
        "gravel-dyn": (lambda: EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST, **opt),
                       10, 50 * E.YR),
        "gravel-held": (lambda: EvolvingChannelSolver(held(E._net(2.0), E.GRAVEL, E.Q, E.S0), E.GRAVEL,
                                                      Xi=0.1, width="fixed", **opt), 10, 50 * E.YR),
        "sand-dyn": (lambda: EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                                   k_w=D.k_w_for_widening_time(r, 0.07), **opt), 10, 5 * D.YR),
        "sand-held": (lambda: EvolvingChannelSolver(held(D.net(r, 2.0), r["c"], r["Q"], r["S0"]), r["c"],
                                                    Xi=0.1, width="fixed", **opt), 10, 5 * D.YR),
        "Y": (lambda: EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                            k_w=Yc._k_w(0.07), **opt), 5, 25 * D.YR),
        "steep-held-1000": (lambda: steep(1000.0, "fixed", opt), 10, D.YR),
        "steep-held-100": (lambda: steep(100.0, "fixed", opt), 10, D.YR),
        "steep-held-10": (lambda: steep(10.0, "fixed", opt), 10, D.YR),
        "steep-dyn-100": (lambda: steep(100.0, "dynamic", opt), 10, D.YR),
    }


def measure(make, nt, dt):
    s = make()
    if OLD is not None:
        for k in ("_floor_table", "_floor_drop"):
            setattr(s, k, types.MethodType(getattr(OLD, k), s))
    cnt = dict(t=0.0, builds=0, calls=0, sys=0, jac=0, newton=0)
    table, system, newton = s._floor_table, s._system, s._newton

    def t_table(Hp, b, mu):
        key = getattr(s, "_floor_key", None)
        t0 = time.perf_counter()
        out = table(Hp, b, mu)
        cnt["t"] += time.perf_counter() - t0
        cnt["calls"] += 1
        cnt["builds"] += int(s._floor_key is not key)
        return out

    def t_system(*a):
        cnt["sys"] += 1
        cnt["jac"] += int(bool(a[-1]))
        return system(*a)

    def t_newton(*a):
        out = newton(*a)
        cnt["newton"] += s.last_iterations
        return out
    s._floor_table, s._system, s._newton = t_table, t_system, t_newton
    parts, done, err = 0, 0, ""
    t0 = time.perf_counter()
    try:
        for _ in range(nt):
            s.evolve(1, dt)
            parts += s.last_substeps
            done += 1
            if time.perf_counter() - t0 > BUDGET:
                err = "budget"
                break
    except Exception as e:                      # noqa: BLE001 (recorded, not hidden)
        err = type(e).__name__ + ": " + str(e)[:60]
    wall = time.perf_counter() - t0
    return dict(wall=wall, cnt=cnt, parts=parts, done=done, nt=nt, err=err, s=s)


if __name__ == "__main__":
    print(__doc__)
    print("TABLE=%s OPTS=%s" % (os.environ.get("TABLE", "as it stands"), ",".join(OPTS)))
    names = sys.argv[1:] or list(cases({}))
    print("%-16s %-5s %8s %8s %6s %7s %7s %6s %6s %5s %6s %6s %5s  %s" % (
        "run", "opt", "wall", "table", "share", "builds", "calls", "newton", "sys", "jac", "b/jac",
        "parts", "done", "note"))
    for name in names:
        for o, opt in OPTS.items():
            make, nt, dt = cases(opt)[name]
            m = measure(make, nt, dt)
            c = m["cnt"]
            print("%-16s %-5s %8.2f %8.2f %6.3f %7d %7d %6d %6d %5d %6.2f %6d %2d/%-2d  %s" % (
                name, o, m["wall"], c["t"], c["t"] / m["wall"], c["builds"], c["calls"], c["newton"],
                c["sys"], c["jac"], c["builds"] / max(c["jac"], 1), m["parts"], m["done"], m["nt"],
                m["err"]), flush=True)
