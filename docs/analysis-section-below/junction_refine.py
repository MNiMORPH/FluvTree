"""
A tributary building into a deeper trunk on a mobile bed, refined in cell
size: the junction's counterpart of docs/analysis-outlet-cell/
outlet_face_check.py. Sand Y (tests/test_dynamic_confluence.py's closure,
slope 1.5e-4, valleys 5/3 m wide per m3/s): tributary 0 of 11,500 m3/s and
tributary 1 of 500 m3/s join at x = 60 km a trunk of 12,000 m3/s to base level
at 200 km (normal flow there). Cells of dx centered on nodes: tributaries'
nodes at dx/2 ... 60 km - dx/2, trunk's at 60 km + dx/2 ...; the junction reach
is dx long. Tributary 0's head at the closure's load of the slope (S0);
tributary 1's head supplied at 3 times that load for its discharge (it
aggrades towards the trunk). Xi 0.1, banks of widening time 0.07 yr, width on
its law; 200 yr in steps of 5 yr; cells of 4, 2, 1 and 0.5 km; with
junction="level" (this branch: the section below and the face below the
tributary's end felt and carried) and "energy". Printed: the rise of the
thalweg of tributary 1 at 1, 3, 10 and 30 km above the junction and of the
trunk 1 km below it [m] (linear between nodes), the parts the steps took,
and for the rise 1 km above the junction the difference from the 0.5-km run
and the ratio of successive differences (2: first order; 4: second).

Run: PYTHONPATH=src:tests python docs/analysis-section-below/junction_refine.py level|energy [dx ...]
WIDTH=fixed: the width held at the width law's balance at the start.
(each spacing may be run in its own process; the differences and ratios are then formed from the
lines printed, in NOTES.md)
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
import test_dynamic_confluence as T     # noqa: E402
from fluvtree.processes import build_network                         # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402

print(__doc__)
S, XJ, XB = T.S, 60e3, 200e3
Q0, Q1 = 11500.0, 500.0


def held(s, **kw):
    """WIDTH=fixed: a solver with the width held at that of solver ``s``'s
    start (the width law's own balance), on the same network and state."""
    import os
    if os.environ.get("WIDTH") != "fixed":
        return s
    for si, seg in enumerate(s._segs):
        sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
        s.network.set_segment_field(seg, "b_engineered", s.b[sl].copy())
    return EvolvingChannelSolver(s.network, s.closure, Xi=s.Xi, width="fixed", resume=True, **kw)


def run(dx, junction):
    xt = np.arange(0.5 * dx, XJ, dx)
    xm = np.arange(XJ + 0.5 * dx, XB, dx)
    zm = S * (XB - xm)
    zt = S * (XB - xt)
    Q = [np.full(xt.size, Q0), np.full(xt.size, Q1), np.full(xm.size, Q0 + Q1)]
    nw = build_network([[], [], [0, 1]], [[2], [2], []], x=[xt.copy(), xt.copy(), xm.copy()],
                       z=[zt.copy(), zt.copy(), zm.copy()], Q=Q, B=[q * 5.0 / 3.0 for q in Q],
                       x_bl=XB, z_bl=0.0, water_surface_bl="normal", S0=S)
    nw.set_Q_s_0(3.0 * float(T.SAND.sediment_discharge(Q1, S)), head=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, T.SAND, Xi=0.1, k_w=T._k_w(0.07), junction=junction)
        s = held(s, junction=junction)
        z0 = s.z_t.copy()
        parts = 0
        for _ in range(40):
            s.evolve(1, 5 * T.YR)
            parts += s.last_substeps
    rise = s.z_t - z0
    n = xt.size
    r1 = rise[n:2 * n]
    rm = rise[2 * n:]
    above = [float(np.interp(XJ - d, xt, r1)) for d in (1e3, 3e3, 10e3, 30e3)]
    below = float(np.interp(XJ + 1e3, xm, rm))
    return above, below, parts


junction = sys.argv[1]
spacings = [float(v) for v in sys.argv[2:]] or [4000.0, 2000.0, 1000.0, 500.0]
first = []
for dx in spacings:
    above, below, parts = run(dx, junction)
    first.append(above[0])
    print("%-6s dx %5.0f: rise of tributary 1 at 1, 3, 10, 30 km above the junction %s; trunk 1 km "
          "below %.4f; %d parts" % (junction, dx, " ".join("%.4f" % v for v in above), below, parts),
          flush=True)
if len(spacings) > 2:
    d = [abs(v - first[-1]) for v in first[:-1]]
    print("%-6s rise 1 km above, less that on the finest: %s; ratios %s" % (
        junction, " ".join("%.4f" % v for v in d),
        " ".join("%.2f" % (d[k] / d[k + 1]) for k in range(len(d) - 1) if d[k + 1] > 0)), flush=True)
