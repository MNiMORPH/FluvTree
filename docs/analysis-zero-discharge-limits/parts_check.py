"""
The dry-tributary run of sample_runs.py, two 20-yr steps with tributary 1 off,
writing the thalweg, width and the lengths of the parts of each step, to
compare the sources of 2726f1f with Job A (the parts sequences printed in
NOTES.md).

    PYTHONPATH=<src> python parts_check.py <out.npz>
"""
import sys, warnings
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure
YR = 3.15e7
G = GravelClosure(D=0.03)
XT, XM = np.linspace(0.0, 19e3, 20), np.linspace(20e3, 39e3, 20)
S=0.005
zm = S * (40e3 - XM); zt = zm[0] + S * (XM[0] - XT)
net = build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                     z=[zt.copy(), zt.copy(), zm.copy()],
                     Q=[np.full(20, 100.), np.full(20, 60.), np.full(20, 160.)],
                     B=[np.full(20, 500.)] * 3, x_bl=40e3, z_bl=0.0, water_surface_bl="normal", S0=S)
warnings.simplefilter("ignore")
s = EvolvingChannelSolver(net, G, Xi=0.1, k_w=4.88e-4, friction_fit=10.0/3.0)
s.evolve(2, 20 * YR)
net.set_segment_field(1, "Q", np.zeros(20)); net.set_segment_field(2, "Q", np.full(20, 100.0))
out = {}
s.evolve(1, 20*YR)
out["zt1"] = s.z_t.copy(); out["b1"]=s.b.copy(); out["parts1"]=np.array(s.last_substep_lengths)
s.evolve(1, 20*YR)
out["zt2"] = s.z_t.copy(); out["b2"]=s.b.copy(); out["parts2"]=np.array(s.last_substep_lengths)
np.savez(sys.argv[1], **out)
