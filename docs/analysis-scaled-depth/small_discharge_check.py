"""
Small and zero discharge in the two forms of the hydraulics (``hydraulics_form``
"plain" and "scaled"), on the network of
docs/analysis-discharge-each-step/zero_discharge_check.py (copied here): gravel
(D = 0.03 m), Xi 0.1, k_w 4.880e-4, two tributaries of 100 m3/s, 20 km each (20
nodes), joining a trunk of 20 km; slope 0.005; valley 500 m; normal flow at base
level; no floor, no fitted weight (the solver's defaults); steps of 20 yr. Two
steps on, then four with tributary 1 at f times its discharge (the trunk carrying
the sum). The whole run is made under numpy's errstate(all="call",
under="ignore"): every floating-point event but underflow is logged with the
line of the solver where it arose, and the run goes on (under "raise" the
first event ends the step, which leaves the runs unequal in length).

Columns (per step with tributary 1 at f)
  step     0, 1 on; 2 to 5 at f
  ok       the step finished (no exception) and its last part converged (no
           "Newton did not converge" warning)
  it       Newton iterations of the step's last part
  parts    parts the step was taken in
  sec      seconds
  min h    smallest depth in tributary 1 [m]
  min eta  smallest h / h_ref in tributary 1, h_ref of ``_depth_scale`` (Newton's
           scaled depth; h_ref = 1 where there is no discharge)
  bed vs 0 (summary line) largest |thalweg - thalweg at f = 0|, the same of the
           floodplain [m], and width [m], over the whole network after the four
           steps, against the run of the same form at f = 0
  events   numpy floating-point events (kind, count, the solver's line), and
           whether the state after the run is finite

    PYTHONPATH=src python docs/analysis-scaled-depth/small_discharge_check.py <form> [f ...]
"""

import collections
import sys
import time
import traceback
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
GRAVEL = GravelClosure(D=0.03)
K_W = 4.880e-4
S, QT, B = 0.005, 100.0, 500.0
XT = np.linspace(0.0, 19e3, 20)              # tributaries, 20 km
XM = np.linspace(20e3, 39e3, 20)             # trunk, 20 km
XM_BL = 40e3
DT = 20 * YR


def network():
    zm = S * (XM_BL - XM)
    zt = zm[0] + S * (XM[0] - XT)
    Q = [np.full(XT.size, QT), np.full(XT.size, QT), np.full(XM.size, 2 * QT)]
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()], Q=Q,
                         B=[np.full(XT.size, B)] * 2 + [np.full(XM.size, B)],
                         S0=S, x_bl=XM_BL, z_bl=0.0, water_surface_bl="normal")


def set_trib(net, f):
    net.set_segment_field(1, "Q", np.full(XT.size, f * QT))
    net.set_segment_field(2, "Q", np.full(XM.size, (1.0 + f) * QT))


def run(form, f, on=2, off=4):
    net = network()
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W, hydraulics_form=form)
    trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
    err = None
    events = collections.Counter()

    def log(kind, flag):
        where = [f for f in traceback.extract_stack() if "fluvtree" in f.filename]
        f = where[-1] if where else traceback.extract_stack()[-2]
        events[(kind, "%s:%d %s" % (f.filename.rsplit("/", 1)[-1], f.lineno, f.name))] += 1

    old = np.seterrcall(log)
    with np.errstate(all="call", under="ignore"):
        for k in range(on + off):
            if k == on:
                set_trib(net, f)
            t0 = time.time()
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                try:
                    s.evolve(1, DT)
                except (RuntimeError, FloatingPointError) as e:
                    err = "%s: %s" % (type(e).__name__, str(e)[:120])
            sec = time.time() - t0
            under = any("did not converge" in str(x.message) for x in w)
            ht = s.h[trib]
            eta = (s.h / s._depth_scale())[trib]
            rows.append((k, err is None and not under, s.last_iterations, s.last_substeps, sec,
                         ht.min(), eta.min()))
            if err:
                break
    np.seterrcall(old)
    return s, rows, err, events


if __name__ == "__main__":
    print(__doc__)
    form = sys.argv[1]
    fs = [float(a) for a in sys.argv[2:]] or [1.0, 1e-3, 1e-6, 1e-9, 1e-12, 0.0]
    t0 = time.time()
    end = {}
    for f in fs:
        s, rows, err, events = run(form, f)
        print("form %s, f = %g" % (form, f))
        print("  step  ok     it  parts     sec     min h [m]     min eta")
        for k, ok, it, parts, sec, mh, me in rows:
            print("  %4d  %-5s %3d  %5d  %6.1f  %12.5e  %10.4e" % (k, ok, it, parts, sec, mh, me))
        if err:
            print("  stopped: %s" % err)
        finite = all(np.all(np.isfinite(a)) for a in (s.z_t, s.z_f, s.b, s.h))
        print("  events: %s; state finite: %s" % ("none" if not events else "", finite))
        for (kind, where), k in sorted(events.items()):
            print("    %-10s %6d  %s" % (kind, k, where))
        end[f] = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
        sys.stdout.flush()
    if 0.0 in end:
        z0 = end[0.0]
        print("\nbed vs 0 (form %s): largest |difference| against f = 0 after the steps at f" % form)
        print("  f         thalweg [m]   floodplain [m]   width [m]")
        for f in fs:
            d = [np.max(np.abs(a - b)) for a, b in zip(end[f], z0)]
            print("  %-8g  %12.4e  %14.4e  %10.4e" % (f, *d))
    print("time %.0f s" % (time.time() - t0))
