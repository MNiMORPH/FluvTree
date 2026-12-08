"""State along the reach at the end of a weak-exchange run: which cells are at the
notch, and the channel of the others.  Arguments: river, Xi, years (1-yr steps;
supply x 2; banks responding in 1e-6 yr).  Columns: cell; bank height H [m]; flow
depth h [m]; H / h; channel width b [m]; share of the water over the floodplain
at the center; 'notch' where the bank is one grain high."""
import sys, warnings, subprocess
import numpy as np
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
name, Xi, years = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
r = RIVERS[name]; c = r["c"]
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, 1e-6))
print(__doc__)
print("solver: git", subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip(),
      f"; river {name}, Xi {Xi:g}, {years} yr")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    s.evolve(years, YR)
H = s.z_f - s.z_t
phi = s._section(s.h, H, s.b)["phi"]
notch = H <= c.D * (1 + 1e-6)
print("cells at the notch:", np.flatnonzero(notch).tolist())
for k in list(range(0, 24)) + list(range(88, s._n)):
    print(f"{k:>4} {H[k]:>9.4f} {s.h[k]:>8.4f} {H[k] / s.h[k]:>7.4f} {s.b[k]:>9.1f} {phi[k]:>7.4f} {'notch' if notch[k] else ''}")
