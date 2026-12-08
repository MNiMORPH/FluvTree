"""
The 278-solve harness of docs/analysis-exchange-cost/measure.py (same cases, modes and starts; "old"
rows the exchange cost off, "new" rows on with both terms), on a floodplain with relief.
Usage (from this folder):
  PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow:../analysis-exchange-cost \
      python measure_relief.py RELIEF SHAPE POSITION [new]
RELIEF [m] the floodplain's relief (floodplain_relief, set on the solver after it is built, so every
relief solves the same channel, bed and level); SHAPE "even" or "exponential" (_floodplain_shape);
POSITION the depressions' position p (_depression_position); "new": the new rows only (the old rows do
not depend on p). Printed lines are those of the exchange-cost harness, read by its summary.py.
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import measure as M0                       # docs/analysis-exchange-cost/measure.py

REL, SHAPE, POS = float(sys.argv[1]), sys.argv[2], float(sys.argv[3])
NEW_ONLY = len(sys.argv) > 4 and sys.argv[4] == "new"
M0.TERMS = ("head", "route")
_make = M0.make


def make(case, rise, split, depth, new):
    s = _make(case, rise, split, depth, new)
    s._floodplain_relief, s._floodplain_shape, s._depression_position = REL, SHAPE, POS
    return s


M0.make = make

if __name__ == "__main__":
    print("relief %.3f m, shape %s, position %.2f" % (REL, SHAPE, POS))
    STARTS = ("solver", "divided", "h*1.1", "h*0.9", "h wavy", "sigma*3")
    for case, rises in (("level", (0.5, 0.75, 1.0)), ("energy", (0.5, 0.75, 1.0)),
                        ("alone", (0.25, 0.5, 0.75, 1.0))):
        for rise in rises:
            print("\n=== %s, base level +%.2f m" % (case, rise), flush=True)
            for tag, fit, split, depth in M0.MODES:
                print("  -- %s" % tag, flush=True)
                old_root = None
                for new in (False, True):
                    for start in STARTS + (("old root",) if new else ()):
                        if NEW_ONLY and not new and start != "solver":
                            continue
                        r = M0.run(case, rise, tag, fit, split, depth, new, start, old_root)
                        if isinstance(r, tuple):
                            r, state = r
                            if not new and start == "solver":
                                old_root = state
                        if NEW_ONLY and not new:
                            continue
                        print("    %s %-8s %s" % ("new" if new else "old", start, r), flush=True)
