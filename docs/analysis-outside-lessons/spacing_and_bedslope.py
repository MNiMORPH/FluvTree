"""Two sizes for the test rivers, from the readings of HEC-RAS and D-Flow FM.

1. Samuels' (1989) spacing of sections for a backwater computation, as HEC-RAS
   quotes it: dx <= 0.15 D / S0, with D the bankfull depth of the channel and
   S0 the bed slope; against the spacing of cells the tests use.
2. D-Flow FM's default bed-slope term (Bagnold, AlfaBS = 1, friction angle
   30 degrees) is to first order a diffusion of the bed with diffusivity
   AlfaBS q_s / tan(phi) (per unit of 1 - porosity). The flow gives a bed in
   normal flow the diffusivity m q_s / S0, m = d ln Q_s / d ln S at fixed
   width and discharge (here: by a difference of the closure's fixed-width
   law). Their ratio, AlfaBS S0 / (m tan(phi)).
Inputs: the rivers of analysis-stage2-benchmark/rivers.py (the closure's own
width at the initial slope). Run: PYTHONPATH=../../src python spacing_and_bedslope.py"""
import sys
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, net
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
for name in ("gravel", "sand"):
    r = RIVERS[name]
    c, Q, S0 = r["c"], r["Q"], r["S0"]
    b = float(c.channel_width(Q, S0))
    nw = net(r, 1.0)
    nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    s = EvolvingChannelSolver(nw, c, Xi=0.1, width="fixed")
    D = float(s.h[0])
    dx = float(r["X"][1] - r["X"][0])
    f = lambda S: float(c.sediment_discharge_fixed_width(Q, S, b))
    m = (np.log(f(S0 * 1.001)) - np.log(f(S0 / 1.001))) / (2 * np.log(1.001))
    lim = 0.15 * D / S0
    print("%s: bed slope %.2e, width %.1f m, bankfull depth %.3f m, cells %.0f m" % (name, S0, b, D, dx))
    print("   Samuels: dx <= 0.15 D / S0 = %.0f m; the cells are %.1f times that" % (lim, dx / lim))
    print("   d ln Qs / d ln S = %.2f; bed-slope diffusivity over the flow's own: %.1e"
          % (m, S0 / (m * np.tan(np.radians(30.0)))))
