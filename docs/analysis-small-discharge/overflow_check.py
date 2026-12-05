"""
The overflow change of ``_width_relaxation`` (exp of the kept cells' arg alone)
over whole steps: every run made with the sources on PYTHONPATH and its state
written ("write", with the baseline sources, under numpy's default errstate) or
compared with what was written ("compare", with the changed sources, under
errstate(all="raise", under="ignore"): any floating-point event but underflow
ends the run and is printed).

Runs, each in both hydraulics forms:
  gravel, sand, Y  the three mobile-bed runs of
                   docs/analysis-energy-refusal/with_and_without.py (gravel at
                   twice the supply, 20 steps of 50 yr; sand at twice the
                   supply, 20 steps of 5 yr; sand Y, 10 steps of 25 yr)
  cut f            the network of parts_table.py: two steps of 20 yr on, then
                   three with tributary 1 at f (1e-9, 1e-12, 0) of its discharge

Printed per run: steps, parts summed, and with "compare" whether the run ended
without an event, and the largest |difference| of thalweg, floodplain, width
and depth from the written run [m] (0 everywhere: equal to the bit).

    PYTHONPATH=<src>:<tests>:. python overflow_check.py write|compare <outdir>
"""
import os
import sys
import warnings

import numpy as np

import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc
import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

mode, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
warnings.simplefilter("ignore")
print(__doc__)


def runs(form):
    yield "gravel", lambda: EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST,
                                                  hydraulics_form=form), None, 20, 50 * E.YR
    r = D.RIVERS["sand"]
    yield "sand", lambda: EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                                k_w=D.k_w_for_widening_time(r, 0.07),
                                                hydraulics_form=form), None, 20, 5 * D.YR
    yield "Y", lambda: EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                             k_w=Yc._k_w(0.07), hydraulics_form=form), None, 10, 25 * D.YR
    for f in (1e-9, 1e-12, 0.0):
        yield "cut %g" % f, lambda: EvolvingChannelSolver(Z.network(), Z.GRAVEL, Xi=0.1, k_w=Z.K_W,
                                                          hydraulics_form=form), f, 5, Z.DT


for form in ("plain", "scaled"):
    for name, make, f, nt, dt in runs(form):
        s = make()
        parts, err = 0, None
        state = (np.errstate(all="raise", under="ignore") if mode == "compare"
                 else np.errstate())
        with state:
            try:
                for k in range(nt):
                    if f is not None and k == 2:
                        Z.set_trib(s.network, f)
                    s.evolve(1, dt)
                    parts += s.last_substeps
            except (FloatingPointError, RuntimeError) as e:
                err = "%s at step %d: %s" % (type(e).__name__, k + 1, str(e)[:100])
        got = dict(zt=s.z_t, zf=s.z_f, b=s.b, h=s.h)
        path = os.path.join(outdir, "%s_%s.npz" % (form, name.replace(" ", "_")))
        line = "%-6s %-10s steps %2d  parts %4d" % (form, name, nt, parts)
        if mode == "write":
            np.savez(path, **got)
            line += "  %s" % (err or "")
        else:
            with np.load(path) as w:
                d = [np.max(np.abs(got[k] - w[k])) for k in ("zt", "zf", "b", "h")]
            line += "  events: %s  |diff| thalweg %.1e floodplain %.1e width %.1e depth %.1e" % (
                err or "none", *d)
        print(line, flush=True)
