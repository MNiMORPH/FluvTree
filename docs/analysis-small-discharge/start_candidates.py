"""
Candidates for the start of the solve after a change of discharge, measured on
the network of parts_table.py (two steps of 20 yr on, then six with tributary 1
at f times its discharge, the trunk carrying the sum), with the sources given
on PYTHONPATH (the baseline: the candidates are put in by a wrapper of
``_take_state``, which acts where the discharge read differs from the last):

  last    the solver's own: the depth of the last step
  scaled  h (Q_new / Q_old)^(3/5) where the discharge changed (0 where Q_new
          is 0; where Q_old is 0 the solver's start from critical depth)
  flow    the flow alone on the present bed at the new discharge
          (``_flow_only``, tol 1e-9 m, max_iter 40) from the last depth, its
          depths taken where it converged
  both    scaled, then the flow alone from there

Columns: as parts_table.py (step 1 is the first after the change; parts,
failed solves, Newton iterations summed over every solve of the step,
every accepted part converged, smallest depth in tributary 1 [m], wall time
[s]), and "flow ok": whether the flow alone converged (flow, both; first
step).

    PYTHONPATH=<src>:. python start_candidates.py <form> <candidate> <f>
"""
import sys
import time
import warnings

import numpy as np

import zero_discharge_check as Z
import parts_table as P
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


def install(s, candidate, note):
    take = s._take_state

    def _take_state():
        Q_old = s._Qn.copy()
        take()
        if np.array_equal(Q_old, s._Qn) or candidate == "last":
            return
        if candidate in ("scaled", "both"):
            ratio = np.where(Q_old > 0, s._Qn / np.where(Q_old > 0, Q_old, 1.0), 1.0)
            s.h = s.h * ratio ** 0.6
        if candidate in ("flow", "both"):
            h, ok = s._flow_only(tol=1e-9, max_iter=40)
            note["flow ok"] = ok
            if ok:
                s.h = h
        s._part = s._fill_rate = s._net_accepted = None

    s._take_state = _take_state


if __name__ == "__main__":
    form, candidate, f = sys.argv[1], sys.argv[2], float(sys.argv[3])
    print(__doc__)
    warnings.simplefilter("ignore")
    net = Z.network()
    s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form)
    trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
    s.evolve(2, Z.DT)
    note = {}
    install(s, candidate, note)
    Z.set_trib(net, f)
    tally = P.counting(s)
    print("form %s, start %s, f = %g" % (form, candidate, f))
    print("  step  parts  fail  iters  conv   min h [m]     sec")
    for k in range(P.STEPS_AFTER):
        tally.update(iters=0, fail=0)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            err = None
            try:
                s.evolve(1, Z.DT)
            except RuntimeError as e:
                err = str(e)[:160]
        under = any("did not converge" in str(x.message) for x in w)
        print("  %4d  %5d  %4d  %5d  %-5s  %11.4e  %6.1f" % (
            k + 1, s.last_substeps, tally["fail"], tally["iters"], err is None and not under,
            s.h[trib].min(), time.time() - t0), flush=True)
        if err:
            print("  stopped:", err)
            break
    print("  flow ok:", note.get("flow ok", "-"))
