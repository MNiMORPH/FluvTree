"""Prototype: the section's fitted length (proto_fit_length.py) together with the bank-crossing part
control (proto_crossing.py, delta 3 mm and 1 cm): the lone reach's bankfull fill in one 0.2-yr step
and the light Y's one 0.1-yr step, against their 200-step runs with the section's length alone
(proto_fit_length_output.txt).
Run: python proto_both.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
import beaver_y as Y
from proto_fit_length import patch, run
from proto_crossing import guard
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)
print(__doc__)
LAST = np.arange(22, 30)
for delta in (0.01, 0.003):
    net, s = Y.build("divided")
    s._friction_fit = 10.0 / 3.0
    patch(s); guard(s, delta)
    d, tot = run(s, 0.1, 1)
    print("Y    delta %.3f N 1 (%3d parts) dz_t 4-9 %s oe %+.4f" % (delta, tot, d[4:10], oe_amp(d, np.arange(5, 10))))
    net, s = reach.build(n=30, rise=0.3, fit=10.0 / 3.0)
    patch(s); guard(s, delta)
    d, tot = run(s, 0.2, 1)
    print("fill delta %.3f N 1 (%3d parts) dz_t 22-29 %s oe %+.4f" % (delta, tot, d[LAST], oe_amp(d, LAST[:-1])))
