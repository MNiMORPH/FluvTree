"""Diagnosis of the held-jump and held-jump-deep runs that end in an exception.
Each run under a 120 s alarm; NT 10 steps of 1 yr as critical_runs.py.
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/jump_rerun_diag.py"""
import signal, sys, time, warnings, traceback
import numpy as np
from test_dynamic_against_base import YR
import steep_cases as SC

L, BREAK = 10000.0, 5000.0
OPTS = {"none": {}, "both": dict(stability_floor=0.1, friction_fit=10.0 / 3.0)}


def alarm(*_):
    raise TimeoutError("120 s alarm")


signal.signal(signal.SIGALRM, alarm)
for case, banks in (("held-jump", 1.0), ("held-jump-deep", 30.0)):
    for opt, o in OPTS.items():
        for dx in (1000.0, 100.0, 10.0):
            s, x = SC.make("held", "jump", dx, L, supply=1.0, banks=banks, **o)
            z0 = s.z_t.copy()
            done, exc = 0, None
            signal.alarm(120)
            t0 = time.perf_counter()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    for _ in range(10):
                        s.evolve(1, YR)
                        done += 1
                except Exception as e:  # noqa: BLE001 (recorded)
                    exc = e
            signal.alarm(0)
            print("=== %s opt=%s dx=%g: steps done %d/10, wall %.1f s" % (case, opt, dx, done, time.perf_counter() - t0))
            if exc is None:
                print("   no exception")
                continue
            print("   exception class: %s" % type(exc).__name__)
            print("   message: %s" % str(exc))
            bank = s.z_f - s.z_t
            i = int(np.argmin(bank))
            dz = s.z_t - z0
            print("   least bank height: node %d, x - 5000 m = %+.1f m, bank %.6g m, depth h %.6g m, thalweg change %+.6g m"
                  % (i, x[i] - BREAK, bank[i], s.h[i], dz[i]))
            if case == "held-jump-deep":
                j = int(np.searchsorted(x, BREAK))
                lo = max(0, j - 6)
                idx = np.arange(lo, min(x.size, lo + 12))
                print("   thalweg change at the 12 nodes around the break (x-5000 [m]: dz [m]):")
                print("   " + "  ".join("%+.0f: %+.5g" % (x[k] - BREAK, dz[k]) for k in idx))
                print("   sign of successive differences:", "".join("+" if d > 0 else "-" for d in np.diff(dz[idx])))
            sys.stdout.flush()
