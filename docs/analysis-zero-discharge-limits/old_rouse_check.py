"""
load_above at no bank (eta = 0) as the flow's depth falls, with the Rouse
number of the gravel closure at the depths and friction slopes of node j in
zero_limits_check_output.txt: as now (``part`` 1 where the height is at or
below the profile's base) and as at 2726f1f (``part`` 0 where the profile's
integral underflows to zero).

    PYTHONPATH=src python old_rouse_check.py <path of base.py at 2726f1f>
"""
import importlib.util
import sys

import numpy as np

from fluvtree.closures.gravel import GravelClosure

spec = importlib.util.spec_from_file_location("old_base", sys.argv[1])
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
c = GravelClosure(D=0.03)
# (f, depth, friction slope) of node j, from zero_limits_check_output.txt
for f, h, S in ((1, 5.8916e-01, 4.9999e-03), (1e-3, 9.3375e-03, 4.9999e-03),
                (1e-6, 2.1659e-04, 1.4049e-03), (1e-9, 3.6974e-06, 1.0967e-03),
                (1e-12, 4.1640e-08, 3.4252e-03), (0, 0.0, 0.0)):
    with np.errstate(all="raise", under="ignore"):
        new = c.load_above(0.0, h, S)
        was = old.TransportClosure.load_above(c, 0.0, h, S)
        P = float(np.atleast_1d(c.rouse_number(h, S))[0]) if h > 0 else np.inf
    print("f %-6g Rouse number %-10.4g top now %.3f (lift %.3f), at 2726f1f %.3f (lift %.3f)"
          % (f, P, new[0][0], new[1][0], was[0][0], was[1][0]))
