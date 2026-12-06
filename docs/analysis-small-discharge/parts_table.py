"""
The first step after a tributary's discharge is cut to f times what it was, and
the five steps after it, in the evolving channel, on the network of
docs/analysis-discharge-each-step/zero_discharge_check.py (copied here):
gravel (D = 0.03 m), Xi 0.1, k_w 4.880e-4, two tributaries of 100 m3/s, 20 km
each (20 nodes), joining a trunk of 20 km (20 nodes); slope 0.005; valley
500 m; normal flow at base level; solver defaults (no floor, no fitted
weight); steps of 20 yr; tol 1e-6 m, max_iter 50. Two steps with every
discharge as built, then six with tributary 1 at f times its discharge (the
trunk carrying the sum).

The run is made under numpy's errstate(all="call", under="ignore"): every
floating-point event but underflow is counted with the solver's line where it
arose, and the run goes on.

Columns (one row per step after the change; step 1 is the first)
  step   1 to 6
  parts  accepted parts of the step (``last_substeps``)
  fail   solves that did not converge and were followed by a halved part
  iters  Newton iterations summed over every solve of the step, failed ones too
  conv   every accepted part converged (no "Newton did not converge" warning)
  min h  smallest depth in tributary 1 at the end of the step [m]
  sec    wall time of the step [s] (the machine is shared: compare within a run)
Summary line: sediment budget over the six steps, (V_end - V_start) less the
sum over accepted parts of (supply - outflow) times the part's length [m^3]
(``stored_volume``, ``boundary_fluxes`` at the end of each part), and that
over |V_end - V_start|.

    PYTHONPATH=<src> python parts_table.py <form> <f> [<out.npz>]
    WIDTH=fixed: the width held at the width law's balance at the start
    (the solver built again with width="fixed" on the same state).

<out.npz> (optional): thalweg, floodplain, width, depth after each of the six
steps, for a comparison of two sources.
"""

import collections
import sys
import time
import traceback
import warnings

import numpy as np

import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

STEPS_AFTER = 6


def held(s, **kw):
    """WIDTH=fixed: a solver with the width held at that of solver ``s``'s
    start (the width law's own balance), on the same network and state."""
    import os
    if os.environ.get("WIDTH") != "fixed":
        return s
    for si, seg in enumerate(s._segs):
        sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
        s.network.set_segment_field(seg, "b_engineered", s.b[sl].copy())
    return EvolvingChannelSolver(s.network, s.closure, Xi=s.Xi, width="fixed", resume=True, **kw)


def counting(s):
    """Wrap the solver's ``_newton`` and ``_finish_step`` to count iterations
    and failed solves, and to log the outflow of every accepted part."""
    tally = dict(iters=0, fail=0, parts=[])
    newton, finish = s._newton, s._finish_step

    def _newton(dt, tol, max_iter):
        out = newton(dt, tol, max_iter)
        tally["iters"] += s.last_iterations
        tally["fail"] += 0 if out[4] else 1
        tally["dt"] = dt
        return out

    def _finish_step():
        finish()
        sup, out = s.boundary_fluxes()
        tally["parts"].append((tally["dt"], sup, out))

    s._newton, s._finish_step = _newton, _finish_step
    return tally


def run(form, f):
    net = Z.network()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form)
        s = held(s, hydraulics_form=form)
    trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
    events = collections.Counter()

    def log(kind, flag):
        where = [x for x in traceback.extract_stack() if "fluvtree" in x.filename]
        x = where[-1] if where else traceback.extract_stack()[-2]
        events[(kind, "%s:%d %s" % (x.filename.rsplit("/", 1)[-1], x.lineno, x.name))] += 1

    rows, states, err = [], [], None
    old = np.seterrcall(log)
    with np.errstate(all="call", under="ignore"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.evolve(2, Z.DT)
        Z.set_trib(net, f)
        tally = counting(s)
        V0 = s.stored_volume()
        for k in range(STEPS_AFTER):
            tally.update(iters=0, fail=0)
            t0 = time.time()
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                try:
                    s.evolve(1, Z.DT)
                except (RuntimeError, FloatingPointError) as e:
                    err = "%s: %s" % (type(e).__name__, str(e)[:160])
            sec = time.time() - t0
            under = any("did not converge" in str(x.message) for x in w)
            rows.append((k + 1, s.last_substeps, tally["fail"], tally["iters"],
                         err is None and not under, s.h[trib].min(), sec))
            states.append(np.concatenate([s.z_t, s.z_f, s.b, s.h]))
            if err:
                break
    np.seterrcall(old)
    V1 = s.stored_volume()
    flux = sum(dt * (sup - out) for dt, sup, out in tally["parts"])
    return rows, err, events, (V1 - V0 - flux, (V1 - V0 - flux) / abs(V1 - V0)), states


if __name__ == "__main__":
    form, f = sys.argv[1], float(sys.argv[2])
    print(__doc__)
    rows, err, events, budget, states = run(form, f)
    print("form %s, f = %g" % (form, f))
    print("  step  parts  fail  iters  conv   min h [m]     sec")
    for k, parts, fail, it, ok, mh, sec in rows:
        print("  %4d  %5d  %4d  %5d  %-5s  %11.4e  %6.1f" % (k, parts, fail, it, ok, mh, sec))
    if err:
        print("  stopped: %s" % err)
    print("  budget: %.4e m3, relative %.3e" % budget)
    print("  floating-point events: %s" % ("none" if not events else ""))
    for (kind, where), k in sorted(events.items()):
        print("    %-10s %6d  %s" % (kind, k, where))
    if len(sys.argv) > 3:
        np.savez(sys.argv[3], states=np.array(states))
