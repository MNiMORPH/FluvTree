"""Is the alternation of channel width from cell to cell tied to the absence of
narrowing?  Sand river, supply x 2, steps of 1 yr, banks responding in 1e-6 yr.
Arguments: Xi, k_n ('default' for 8 Xi), years.  Printed for cells 4 to 23: channel
width b [m] and bank height / flow depth; then the mean absolute second difference
of b over those cells as a fraction of the mean b (zero for a width that changes
linearly along the reach; a +-d alternation gives 4 d / b)."""
import sys, warnings, subprocess
import numpy as np
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
Xi, years = float(sys.argv[1]), int(sys.argv[3])
k_n = None if sys.argv[2] == "default" else float(sys.argv[2])
r = RIVERS["sand"]
s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=Xi, k_w=k_w_for_widening_time(r, 1e-6), k_n=k_n)
print(__doc__)
print("solver: git", subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip(),
      f"; Xi {Xi:g}, k_n {s.k_n:g}, k_w {s.k_w:g}, {years} yr")
warnings.simplefilter("ignore")
sub = 0
for _ in range(years):
    s.evolve(1, YR); sub += s.last_substeps > 1
H = s.z_f - s.z_t
print("b  :", " ".join("%.1f" % v for v in s.b[4:24]))
print("H/h:", " ".join("%.4f" % v for v in (H / s.h)[4:24]))
b = s.b[4:24]
print("mean |second difference of b| / mean b: %.5f ; steps taken in parts: %d" % (np.abs(np.diff(b, 2)).mean() / b.mean(), sub))
