"""
A lake behind a rock sill with the standard self-formed closures (GravelBed as
GRLP, SandBed as SRLP; no b_engineered), backwater on, with and without the
critical-depth control (NOTES.md, "Critical-depth control", AW's request of
2026-12-09). Two geometries: the single reach of tests/test_critical_control.py
(valley 1000 m wide here, so the width is self-formed) and the inner-lake example
with its engineered width removed.

Run from the worktree root:
    PYTHONPATH=src python docs/analysis-rock-backwater/self_formed_sill.py reach|inner gravel|sand on|off
"""
import importlib.util
import signal
import sys
import time
import traceback
import warnings

import numpy as np

from fluvtree.processes import GravelBed, SandBed, build_network

YR = 3.15e7
G = 9.805
geom, closure, control = sys.argv[1:4]
WALL = float(sys.argv[4]) if len(sys.argv) > 4 else 60.0   # [s] per run


class OutOfTime(Exception):
    pass


def _alarm(*_):
    raise OutOfTime("no further in %g s of wall time" % WALL)


signal.signal(signal.SIGALRM, _alarm)


def process_for(rn):
    kw = dict(valley_confined=True, backwater=True, water_level="normal",
              rock_K=0.0, floor_scale=0.5)
    if closure == "gravel":
        p = GravelBed(rn, D=0.005, **kw)
    else:
        p = SandBed(rn, D=0.5e-3, n=0.035, tau_crit_bank=6.0, **kw)
    if control == "off":
        p._hydraulics.critical_band = None
    return p


def reach():
    """Lake floor 8 m for 1 km, rock crest node at 12 m, slope 0.02 below; dx 50 m,
    200 m^3/s, valley 1000 m; rock 50 m down except at the crest."""
    dx = 50.0
    x = np.arange(0.0, 2000.0 + 1.0, dx)
    x_bl = x[-1] + dx
    z = np.where(x < 1000.0, 8.0, 12.0 - 0.02 * (x - 1000.0))
    rn = build_network([[]], [[]], x=[x], z=[z], Q=[np.full(x.size, 200.0)],
                       B=[np.full(x.size, 1000.0)], x_bl=x_bl,
                       z_bl=12.0 - 0.02 * (x_bl - 1000.0), Q_s_0=0.0)
    rn.set_segment_field(0, "z_floor", np.where(x == 1000.0, z, z - 50.0))
    return rn, 0, int(np.nonzero(x == 1000.0)[0][0]), 1.0 * YR, 10


def inner():
    sp = importlib.util.spec_from_file_location(
        "il", "examples/five_rivers/five_rivers_inner_lake.py")
    il = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(il)
    rn, sill = il.make_network()
    for s in rn.segment_ids:
        rn.remove_segment_field(s, "b_engineered")
    return rn, 2, sill, il.DT, 20


rn, seg, sill, dt, nt = (reach if geom == "reach" else inner)()
print("%s, %s, control %s" % (geom, closure, control))
try:
    p = process_for(rn)
    hyd = p._hydraulics
    t = 0.0
    t0 = time.time()
    signal.alarm(int(WALL))
    w = []
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        p.step(dt=1e-6 * YR, nt=1)
        for k in range(nt + 1):
            if k:
                p.step(dt=dt, nt=1)
                t += dt / YR
            s = p.solver if hasattr(p, "solver") else None
            i0 = hyd.solver._starts[seg]
            i, u = i0 + sill, i0 + sill - 1
            z = rn.get_segment_field(seg, "z")
            ws = rn.get_segment_field(seg, "water_surface")
            Q = hyd._Q[i]
            hc = (Q * Q / (G * hyd.b[i] ** 2)) ** (1 / 3.0)
            if k in (0, 1, nt // 2, nt) or geom == "reach":
                print("  t %6.1f yr: crest %.2f m, Fr crest %.3f (max %.3f), ws at crest %.2f, "
                      "just above %.2f, crest + 1.5 h_c %.2f (h_c %.3f), width at crest "
                      "%.1f m, just above %.1f m"
                      % (t, z[sill], hyd.froude[i], np.nanmax(hyd.froude), ws[sill],
                         ws[sill - 1], z[sill] + 1.5 * hc, hc, hyd.b[i], hyd.b[u]),
                      flush=True)
    signal.alarm(0)
    print("  finished %d steps in %.1f s" % (nt, time.time() - t0))
except OutOfTime as e:
    print("  STOPPED at t %.1f yr: %s (inside a step)" % (t, e))
except Exception:
    print("  ERROR:")
    traceback.print_exc(limit=3, file=sys.stdout)
for m in sorted(set(str(m.message)[:150] for m in w))[:6]:
    print("   warning:", m)
