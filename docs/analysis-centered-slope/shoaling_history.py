"""Sand river, Xi = 0, supply x 2, steps of 1 yr (banks responding in 1e-6 yr): the
shoalest channel through time.  Columns: time [yr]; lowest bank height / flow depth
along the reach; the cell that has it; its bank height [m] and channel width [m];
cells whose bank is one grain high (notch).  Printed every 50 yr, and at the year
of the lowest value of the run."""
import sys, warnings, subprocess
import numpy as np
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["sand"]; c = r["c"]
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.0, k_w=k_w_for_widening_time(r, 1e-6))
print(__doc__)
print("solver: git", subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip())
rows = []; warnings.simplefilter("ignore")
for t in range(1, 2001):
    s.evolve(1, YR)
    H = s.z_f - s.z_t; k = int(np.argmin(H / s.h))
    rows.append((t, H[k] / s.h[k], k, H[k], s.b[k], int(np.sum(H <= c.D * (1 + 1e-6))), s.last_substeps))
low = min(rows, key=lambda x: x[1])
for row in rows:
    if row[0] % 50 == 0 or row is low:
        print("%6d %8.4f %4d %8.4f %9.1f %3d" % row[:6] + ("   <- lowest of the run" if row is low else ""))
print("steps taken in more than one part:", sum(1 for x in rows if x[6] > 1))
