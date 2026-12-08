"""The floodplain's own Froude number just over the bank top, relief 0.1 m (ground
above the bank top) against flat, at one section of the junction case's start."""
import sys; sys.path[:0]=["src","tests"]
import warnings; warnings.simplefilter("ignore")
import numpy as np
import test_dynamic_confluence as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
for rel in (0.0, 0.1):
    s = EvolvingChannelSolver(T._network(8000.0, 4000.0, 2.0), T.SAND, Xi=1.0, k_w=T._k_w(1e-6), junction="level", floodplain_relief=rel)
    H = s.z_f - s.z_t
    for y in (1e-6, 1e-4, 1e-2, 0.1):
        Fc, Ff = s._froude_parts(H + y, H, s.b)
        print("rel %.1f over %.0e: Fr_f max %.4g, Fr_c max %.4g" % (rel, y, Ff.max(), Fc.max()))
