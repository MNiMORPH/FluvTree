"""
The face below a tributary's end carrying the section below it (commit efad04b, reverted in the
next commit): the sand Y of tests/test_dynamic_confluence.py (8,000 + 4,000 m3/s, 2-km nodes, heads
supplied at twice the 8,000-m3/s tributary's load, Xi 1, banks of widening time 1e-6 yr; the run of
sand_y.py, defaults), junction="level", 8 steps of 25 yr. Printed after each step: thalweg [m],
depth [m] and channel width [m] of tributary 1's last two nodes and of the trunk's first node, and
tributary 1's last node's bank height [m]. Run on a copy of f0faf26 (the fade alone) and of efad04b
(with the face).

Run (from the root of a copy of either commit): PYTHONPATH=src:tests python face_runaway.py
"""
import sys, warnings, numpy as np
sys.path.insert(0,'tests')
import test_dynamic_confluence as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
s = E(T._network(8000.0, 4000.0, 2.0), T.SAND, Xi=1.0, k_w=T._k_w(1e-6), junction="level")
warnings.simplefilter("ignore")
t=s._trib_end; m=s._down[t[0]]
for k in range(8):
    s.evolve(1, 25*T.YR)
    H=s.z_f-s.z_t
    print(k, "zt", np.round(s.z_t[[t[1]-1,t[1],m]],3), "h", np.round(s.h[[t[1]-1,t[1],m]],3), "b", np.round(s.b[[t[1]-1,t[1],m]],1), "H", np.round(H[[t[1]],],2), flush=True)
