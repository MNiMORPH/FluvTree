"""
The prototype table (table_fast.py) against the solver's `_floor_table` and
`_floor_drop`, on the states of several solvers: values and time.

States: for each solver below, its start, and its start with the bank height
and width moved by 1e-7 of themselves (a column of the Jacobian), and with
the depth 1.3 and 0.7 times (for `_floor_drop`).
  gravel-dyn    cost.py's gravel river at twice the supply, width on its law
  sand-dyn      cost.py's sand river at twice the supply, width on its law
  held-uniform  steep_cases.py, held width, Froude 1.3, 10-m nodes over 500 m
  held-jump     steep_cases.py, held width, Froude 1.3 above 0.7, 10-m nodes
  dyn-uniform   steep_cases.py, cobble, width on its law, Froude 1.37
  two-band      the channel with a floodplain of docs/analysis-two-bands
                (twoband_lib), plain hydraulics, 10-m nodes, held width
each with stability_floor 0.1, and friction_fit 10/3 and none, and
hydraulics_form "plain" and "scaled".
Columns:
  edges, E, D   largest |fast - solver's| over the table's entries [m]
  same          whether the two tables are equal to the bit
  drop          largest |fast - solver's| of D from `_floor_drop` at the
                three depths [m]; drop_same: to the bit
  t_old, t_new  time of one build [ms] (median of 5)
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/table_check.py
"""
import time, warnings
import numpy as np
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import test_evolving_channel as E
import test_dynamic_against_base as Dm
import steep_cases as SC
import table_fast as TF

warnings.simplefilter("ignore")


def solvers(fit, form):
    o = dict(stability_floor=0.1, friction_fit=fit, hydraulics_form=form)
    yield "gravel-dyn", EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST, **o)
    r = Dm.RIVERS["sand"]
    yield "sand-dyn", EvolvingChannelSolver(Dm.net(r, 2.0), r["c"], Xi=0.1,
                                            k_w=Dm.k_w_for_widening_time(r, 0.07), **o)
    yield "held-uniform", SC.make("held", "uniform", 10.0, 500.0, **o)[0]
    yield "held-jump", SC.make("held", "jump", 10.0, 500.0, level=0.5, **o)[0]
    yield "dyn-uniform", SC.make("dynamic", "uniform", 10.0, 500.0, **o)[0]
    yield "two-band", two_band(o)


def two_band(o):
    """A channel 50 m wide with banks 0.6 m high in a valley 300 m wide, Q 50
    m3/s, gravel D 30 mm, bed slope 0.004, 10-m nodes over 500 m, the flow
    just over the banks (docs/analysis-two-bands: the range between the two
    ranges of n < mu)."""
    from fluvtree.processes import build_network
    from fluvtree.closures.gravel import GravelClosure
    x = np.arange(0.0, 500.0, 10.0)
    zf = 0.004 * (500.0 - x)
    nw = build_network([[]], [[]], x=[x], z=[zf], Q=[np.full(x.size, 50.0)], B=[np.full(x.size, 300.0)],
                       x_bl=500.0, z_bl=0.0, water_surface_bl="normal", Q_s_0=0.01)
    nw.set_segment_field(0, "b_engineered", np.full(x.size, 50.0))
    nw.set_segment_field(0, "thalweg", zf - 0.6)
    return EvolvingChannelSolver(nw, GravelClosure(D=0.03), Xi=0.1, width="fixed", **o)


def timed(f, k=5):
    t = []
    for _ in range(k):
        t0 = time.perf_counter()
        f()
        t.append(time.perf_counter() - t0)
    return 1e3 * float(np.median(t))


if __name__ == "__main__":
    print(__doc__)
    print("%-13s %-5s %-6s %-6s %9s %9s %9s %5s %9s %5s %7s %7s" % (
        "solver", "fit", "form", "state", "edges", "E", "D", "same", "drop", "same", "t_old", "t_new"))
    for fit in (10.0 / 3.0, None):
        for form in ("plain", "scaled"):
            for name, s in solvers(fit, form):
                H, b, h = np.maximum(s.z_f - s.z_t, 0.0), s.b.copy(), s.h.copy()
                for state, (Hs, bs) in (("start", (H, b)), ("moved", (H * (1 + 1e-7), b * (1 + 1e-7)))):
                    TF.original(s)
                    t0 = s._floor_table(Hs, bs, 0.1)
                    d0 = [s._floor_drop(h * f, s._floor_raw(h * f, Hs, bs)[0], Hs, bs, 0.1)[0]
                          for f in (1.0, 1.3, 0.7)]
                    to = timed(lambda: (setattr(s, "_floor_key", None), s._floor_table(Hs, bs, 0.1)))
                    TF.install(s)
                    t1 = s._floor_table(Hs, bs, 0.1)
                    d1 = [s._floor_drop(h * f, s._floor_raw(h * f, Hs, bs)[0], Hs, bs, 0.1)[0]
                          for f in (1.0, 1.3, 0.7)]
                    tn = timed(lambda: (setattr(s, "_floor_key", None), s._floor_table(Hs, bs, 0.1)))
                    TF.original(s)
                    if t0["edges"].shape != t1["edges"].shape:
                        print("%-13s %-5s %-6s %-6s shapes differ %s %s" % (
                            name, fit and "10/3", form, state, t0["edges"].shape, t1["edges"].shape))
                        continue
                    diff = {k: float(np.max(np.abs(t0[k] - t1[k]))) for k in ("edges", "E", "D")}
                    same = all(np.array_equal(t0[k], t1[k]) for k in ("edges", "E", "D", "unstable"))
                    dd = max(float(np.max(np.abs(a - c))) for a, c in zip(d0, d1))
                    dsame = all(np.array_equal(a, c) for a, c in zip(d0, d1))
                    print("%-13s %-5s %-6s %-6s %9.1e %9.1e %9.1e %5s %9.1e %5s %7.1f %7.1f" % (
                        name, fit and "10/3", form, state, diff["edges"], diff["E"], diff["D"], same, dd,
                        dsame, to, tn), flush=True)
