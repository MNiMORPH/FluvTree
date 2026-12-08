"""The cells that close and reopen repeatedly: what are they doing?
Gravel test river, tapered transport, Xi = 0.01, banks widening in 0.07 yr, flat
floodplain, seed from Manning's n, supply twice the initial channel's load; the
solver's own stepping (the loop of EvolvingChannelSolver._march, repeated here so
that each switch can be described; 1-yr steps).
From 70 yr on, for every switch of a cell between open and closed: time; the
part of the step it ended [yr]; cell; which way; then the cell's state after it:
bank height less the seed's [m]; width [m] (the least is 4.09 m); flow depth [m];
share of the water over the floodplain; bank stress over its threshold; channel
Shields stress over the threshold of motion (the taper's join is at 1.2); the
channel's and the floodplain's load [m3/s]; widening and narrowing [m/yr]; and F,
the floodplain's balance over the part [m] (a closed cell reopens where F < 0).
Then, per cell: switches, and the times it spent open and closed between them.
Run: PYTHONPATH=../../src python flicker_probe.py [budget s]"""
import sys, time, collections
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, Hs, tol = s._n, s._seed_height, 1e-6
print(__doc__)
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())
closed = np.zeros(n, bool); events = collections.defaultdict(list)
t, part, t0, shown, fails = 0.0, 1.0, time.time(), 0, 0
def describe(j, F):
    H = s.z_f - s.z_t; sc = s._section(s.h, H, s.b)
    tb = c.rho * c.g * s.h[j] * sc["S_channel"][j]
    return "%+.2e %7.2f %.3f %.3f %.3f %.3f %.2e %.2e %8.1f %8.1f %+.2e" % (
        H[j] - Hs, s.b[j], s.h[j], sc["phi"][j], tb / (1 + c.epsilon) / s._tau_c, tb / (c.tau_star_c * c.R * c.rho * c.g * c.D),
        sc["Qc"][j], sc["Qf"][j], s.k_w * sc["widening"][j] * YR, s.k_n * sc["narrowing"][j] * YR, F[j])
print("       t      part cell  way   H-seed       b     h   phi  bank/c bed/c       Qc       Qf    widen   narrow        F")
year = 0
while year < 2000 and time.time() - t0 < budget:
    left = 1.0; part = min(part, 1.0)
    while left > 1e-12:
        part = min(part, left)
        s._closed_fixed = closed.copy(); H0 = s.z_f - s.z_t
        out = s._newton(part * YR, tol, 50)
        if not out[4]:
            fails += 1
            if part > 2.0 ** -24: part *= 0.5; continue
        else:
            H1 = out[1] - out[0]; low = ~closed & (H1 < Hs - 1e-9)
            if low.any():
                frac = float(np.min((H0[low] - Hs) / (H0[low] - H1[low]))); near = low & (H0 - Hs < 1e-4)
                if frac < 1e-6 and near.any(): closed = closed | near
                elif frac < 1e-6: part *= 0.5
                else: part *= 0.98 * frac
                continue
        s.z_t, s.z_f, s.h, s.b = out[:4]
        H1 = s.z_f - s.z_t; F = s._F_accepted
        newly = ~closed & (H1 - Hs < 1e-4) & (H1 < H0); reopen = closed & (F < 0)
        s._finish_step(); t += part; left -= part
        for j in np.flatnonzero(newly | reopen):
            events[j].append((t, "close" if newly[j] else "open"))
            if t > 70 and shown < 60:
                shown += 1
                print("%9.4f %.2e %3d %5s  %s" % (t, part, j, "close" if newly[j] else "open", describe(j, F)))
        closed = (closed | newly) & ~reopen
        part = min(2.0 * part, 1.0)
    year += 1
print("\nstopped at %.2f yr after %.0f s; failed solves %d" % (t, time.time() - t0, fails))
print("per cell: switches in all; after 70 yr: switches, median time closed before reopening [yr], median time open before closing again [yr]")
for j in sorted(events):
    ev = events[j]; late = [e for e in ev if e[0] > 70]
    dc = [b[0] - a[0] for a, b in zip(late[:-1], late[1:]) if a[1] == "close" and b[1] == "open"]
    do = [b[0] - a[0] for a, b in zip(late[:-1], late[1:]) if a[1] == "open" and b[1] == "close"]
    print("  cell %2d: %3d; %3d, %s, %s" % (j, len(ev), len(late), "%.4f" % np.median(dc) if dc else "-", "%.4f" % np.median(do) if do else "-"))
