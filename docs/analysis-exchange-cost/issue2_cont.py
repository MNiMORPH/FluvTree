"""Issue #2 with the route term: from the in-bank root of the rows without the cost (the divided start),
continue in the strength lam of the exchange's terms (a wrapper; nothing in src), each solve from the
last: does the in-bank branch (node 8 under its banks) reach lam = 1, or does it turn over?
Run: PYTHONPATH=../../src:../../tests python issue2_cont.py [terms]"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import test_two_flow as T
from fluvtree.solvers.evolving_channel import _Fwd
terms = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("route",)
net, s = T._beaver_y("two")
net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
H = s.z_f - s.z_t
s.flow_parts = "divided"; s.solve_flow(stability_floor=None)
s.flow_parts, s._sig = "two", None
s.depth_weight = "modal"
s.exchange_cost, s._exchange_terms = "dissipative", terms
orig = s._exchange_two
lam = [0.0]
s._exchange_two = lambda *a: tuple(_Fwd(lam[0] * T_.v, lam[0] * T_.d) for T_ in orig(*a))
for l in np.concatenate([[0.0], np.geomspace(1e-3, 1.0, 16)]):
    lam[0] = l
    try:
        o = s.solve_flow(stability_floor=None, store=True)
    except RuntimeError:
        print("lam %.4f FAILED" % l); break
    print("lam %.4f passes %2d | node 8 over banks %+.4e m | phi8 %.4f phi9 %.4f" % (
        l, s.last_modal_passes, o["h"][8] - H[8], o["floodplain_share"][8], o["floodplain_share"][9]), flush=True)
