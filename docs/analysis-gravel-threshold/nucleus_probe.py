"""The smallest channel that can exist in a valley floor with no channel.
Gravel test river (Q 100 m3/s, valley 500 m, D 30 mm, tapered transport,
Xi = 0.01 so k_n = 0.08, banks of widening time 0.07 yr, no bank taper, no
cross-valley relief). One section with a flat floor at the friction slope S; a
rectangular channel of bank height H and width b is cut into it and the flow
divides by conveyance, so the channel has its share of the water. G is the rate
of change of the width, widening less narrowing [m/yr], with the seed's height
taken out of the bank laws (seed_height 1e-12 m). For each S: the depth of the
sheet of water with no channel; then for each H the largest G over widths from 2 H
to 0.99 of the valley, and the width at which it occurs; then the smallest H of
the scan at which some width has G >= 0 (the smallest channel that does not
heal), its widths of balance, and its share of the water.
Run: PYTHONPATH=../../src python nucleus_probe.py"""
import sys
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 1.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07), seed_height=1e-12)
print(__doc__)
Q, B = 100.0, 500.0
Hs = 10.0 ** np.linspace(-3, 0.7, 75)
for S in (0.003, 0.005, 0.008, 0.011, 0.015):
    one = np.ones(1)
    y0 = s._face_depth(0 * one, 50.0 * one, B * one, Q * one, S * one, 0.3 * one)[0]
    print("\nS = %.4f: sheet %.3f m deep with no channel; Shields stress of the sheet over the banks' threshold: %.3f" % (
        S, y0, y0 * S / (c.R * c.D) / ((1 + c.epsilon) * c.tau_star_c)))
    first = None
    for H in Hs:
        bs = np.exp(np.linspace(np.log(2 * H), np.log(0.99 * B), 300)); o = np.ones_like(bs)
        h = s._face_depth(H * o, bs, B * o, Q * o, S * o, (y0 + H) * o)
        sec = s._section(h, H * o, bs, Q=Q * o, B=B * o)
        G = sec["dbdt"] * YR; k = int(np.argmax(G))
        if first is None and G[k] >= 0:
            pos = np.flatnonzero(G >= 0)
            first = (H, bs[pos[0]], bs[pos[-1]], 1 - sec["phi"][pos[0]], 1 - sec["phi"][pos[-1]], h[pos[-1]])
        if H in Hs[::12]:
            print("   H %.4f m: largest G %+.3e m/yr at b = %.2f m" % (H, G[k], bs[k]))
    print("   smallest channel that does not heal: " + ("none up to H = %.2f m" % Hs[-1] if first is None else
          "H = %.4f m; G >= 0 for widths %.2f to %.2f m; its share of the water %.3f to %.3f; depth in it %.3f m" % first))
