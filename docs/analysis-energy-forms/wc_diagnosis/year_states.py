"""Fill case for N years: parts and failed solves per year, and the head-cell
table (state_table.table) at the end of chosen years.
Args: law form rule kappa years show(comma list of years).
Run: timeout 300 python year_states.py wilcock_crowe step law 0 6 1,2,6"""
import sys, time
import numpy as np
from common import make, YR
from state_table import table
law, form, rule, kappa, years = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
show = [int(v) for v in sys.argv[6].split(",")] if len(sys.argv) > 6 else []
s = make(law, rule, kappa, form)
fails = [0]; solves = [0]; orig = s._newton
def newton(*a, **k):
    out = orig(*a, **k); solves[0] += 1
    if not out[4]: fails[0] += 1
    return out
s._newton = newton
t0 = time.time(); parts = 0
print("law %s, energy %s, face %s, kappa %g" % (law, form, rule, kappa))
for y in range(1, years + 1):
    s.evolve(nt=1, dt=YR); parts += s.last_substeps
    print("year %d: parts %d (cum %d), solves cum %d, failed cum %d, closed %d, %.0f s" % (y, s.last_substeps, parts, solves[0], fails[0], int(s._closed.sum()), time.time() - t0), flush=True)
    if y in show:
        table(s, s.z_t, s.z_f, s.h, s.b, NC=8)
