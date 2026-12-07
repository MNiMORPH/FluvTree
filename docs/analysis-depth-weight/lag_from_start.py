"""
The lagged weights from the solver's own start (the state the build's solve_flow starts from: the depths
as they stand, sigma of `_sigma_start`), not from the build's solution: the light Y at the four levels and
the fixed-channel cases at dx 200 and 1000 m, trial "modal" and "sbar.K". Printed: converged, passes,
max |h - h(start from the build's solution)| [m].
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow:../analysis-split-weight:. python lag_from_start.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as YT
import fixed_cases as FC
import trial_modal as TM


def lagged(s, h, sig, trial):
    TM.attach(s, trial)
    s.split_weight = None
    s._friction_fit, s._outlet_fit = 10 / 3, True
    try:
        return TM.solve_lagged(s, h, sig)
    finally:
        s._friction_fit, s._outlet_fit = None, False


def both(make, trial):
    s = make()
    h0, sg0, ok0, p0 = lagged(s, s.h.copy(), s._sigma_start(s.h), trial)
    s = make()
    s.split_weight = "fitted"
    o = s.solve_flow(stability_floor=None, friction_fit=10 / 3, store=True)
    h1, sg1, ok1, p1 = lagged(s, o["h"].copy(), s._sig.copy(), trial)
    return ok0, p0, ok1, p1, np.max(np.abs(h0 - h1))


print(__doc__)
for trial in ("modal", "sbar.K"):
    print("\ntrial", trial)
    for rise in (None, 0.1, 0.5, 1.0):
        r = both(lambda: YT.setup("two", rise, None, None)[1], trial)
        print("  light Y %-6s from start: %s in %d passes | from the build's solution: %s in %d | max diff %.2e m"
              % ("normal" if rise is None else "+%.1f" % rise, *r), flush=True)
    for name, fp in FC.CASES:
        for dx in (200.0, 1000.0):
            r = both(lambda: FC.make(name, fp, dx, "two"), trial)
            print("  %s (%s) dx %g from start: %s in %d passes | from the build's solution: %s in %d | max diff %.2e m"
                  % (name, fp, dx, *r), flush=True)
