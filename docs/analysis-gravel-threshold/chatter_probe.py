"""Flat floodplain: what is the cell doing when it switches between open and closed
at nearly every step?  The run of active_set.py (states held through a solve,
closings forecast; banks 0.07 yr), with every switch after 60 yr printed, and at
the end the cell that switched most, solved both ways over one step of 0.01 yr
from the same state: held closed (what does its floodplain balance say, F?) and
held open (where does its bank go?).
Run: PYTHONPATH=../../src python chatter_probe.py"""
import sys, time, collections
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, Hs = s._n, s._seed_height
print(__doc__)
closed = np.zeros(n, bool); count = collections.Counter(); shown = 0
t, dt, t0, steps, fails = 0.0, 1.0, time.time(), 0, 0
def cell(j):
    H = s.z_f - s.z_t; sc = s._section(s.h, H, s.b)
    tb = c.rho * c.g * s.h[j] * sc["S_channel"][j] / (1 + c.epsilon) / s._tau_c
    return "bank - seed %.2e m, width %.2f m (least %.2f), depth %.3f m, water over the floodplain %.3f, bank stress / threshold %.3f, channel load %.3e, floodplain load %.3e m3/s" % (
        H[j] - Hs, s.b[j], s._least_width(H[j:j + 1])[0], s.h[j], sc["phi"][j], tb, sc["Qc"][j], sc["Qf"][j])
while t < 2000 and time.time() - t0 < 170:
    s._closed_fixed = closed.copy(); H0 = s.z_f - s.z_t
    out = s._newton(dt * YR, 1e-6, 50)
    if not out[4]:
        fails += 1; dt *= 0.5
        if dt < 1e-7: break
        continue
    H1 = out[1] - out[0]; low = ~closed & (H1 < Hs - 1e-9)
    if low.any():
        frac = np.min((H0[low] - Hs) / (H0[low] - H1[low]))
        near = low & (H0 - Hs < 1e-4)
        if frac < 1e-6:
            closed |= near
            for j in np.flatnonzero(near):
                count[j] += 1
            if not near.any(): dt *= 0.5
        else: dt *= 0.98 * frac
        continue
    s.z_t, s.z_f, s.h, s.b = out[:4]; s._finish_step(); t += dt; steps += 1
    H1 = s.z_f - s.z_t; F = s._F_accepted
    newly = ~closed & (H1 - Hs < 1e-4) & (H1 < H0); reopen = closed & (F < 0)
    for j in np.flatnonzero(newly | reopen):
        count[j] += 1
        if t > 60 and shown < 14:
            shown += 1
            print("t %.5f yr, step %.2e yr: cell %d %s (F = %+.3e m); %s" % (t, dt, j, "closes" if newly[j] else "reopens", F[j], cell(j)))
    closed = (closed | newly) & ~reopen
    dt = min(2 * dt, 1.0)
print("\nreached %.3f yr after %d steps and %d failed solves in %.0f s; switches by cell: %s" % (t, steps, fails, time.time() - t0, dict(count.most_common(6))))
j = count.most_common(1)[0][0]
print("cell %d now: closed %s; %s" % (j, closed[j], cell(j)))
print("its neighbors: cell %d: %s" % (j - 1, cell(j - 1)) if j > 0 else "")
print("               cell %d: %s" % (j + 1, cell(j + 1)))
for hold in (True, False):
    for step in (0.01, 0.1):
        cl = closed.copy(); cl[j] = hold; s._closed_fixed = cl
        out = s._newton(step * YR, 1e-6, 50)
        H1 = out[1] - out[0]
        print("  one step of %.2f yr with cell %d held %s: converged %s; its bank ends %.3e m above the seed's height; its F = %+.3e m; its width %.2f m" % (
            step, j, "closed" if hold else "open", out[4], H1[j] - Hs, s._F_accepted[j] if out[4] else np.nan, out[3][j]))
