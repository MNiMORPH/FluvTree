"""Why the standard step breaks the small-step run of 2026-11-28 (sand, supply
x 2, Xi = 1, steps of 0.1 yr, banks of widening time 1e-6 yr): the Jacobian at
the starting state, by step length, bank time and friction weight.
Part 1: condition number of the Jacobian, for the centered form and for the
standard step with the cells' own capacities (a_u 0.5) at friction weights
psi = 0.5, 0.6, 0.75, 1.
Part 2, at a node in mid-reach (50): the direction v in (z_t, z_f, h) that the
cell's two storage rows (whole cell, floodplain) do not see, the width
following; along it, e = d(energy level)/dv and s = d(friction slope)/dv; the
stiffness z = L s / e of the energy equation along v; the same for the depth
alone (z_t, z_f fixed). And the factor by which the standard step multiplies v
from a node to the node above, predicted as
    g = (e + (1 - psi) L s) / (e - psi L s),
beside the factor measured in the weakest direction of the Jacobian (ratio of
its z_t entries at nodes 49 and 50).
Run: PYTHONPATH=../../src python shape_mode.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); print(__doc__)
r = RIVERS["sand"]
def jac(Tw, dt_yr, form, psi):
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, Tw))
    s._energy_form, s._friction_weight, s._face_rule, s._face_upwind = form, psi, ("section" if form == "centered" else "centers"), 0.5
    n = s._n; s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); old = (s.z_t, s.z_f, s.b)
    J = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt_yr * YR, True)[2].toarray()
    return s, J
print("\nPart 1. condition number of the Jacobian at the starting state")
print("banks [yr]  step [yr]   centered    step psi 0.5   psi 0.6    psi 0.75   psi 1")
for Tw in ():
    for dt in (0.01, 0.1, 1.0, 10.0, 100.0):
        row = [np.linalg.cond(jac(Tw, dt, "centered", 0.5)[1])] + [np.linalg.cond(jac(Tw, dt, "step", p)[1]) for p in (0.5, 0.6, 0.75, 1.0)]
        print("%-10g  %-9g  " % (Tw, dt) + "   ".join("%.2e" % v for v in row), flush=True)
print("\nPart 2. the direction the storage rows do not see, node 50")
print("banks [yr]  step [yr]  v = (z_t, z_f, h)            e [-]       s [1/m]     L s / e    depth alone: e, s, L s / e      | g predicted at psi 0.5, 0.6, 0.75, 1 | g measured at psi 0.5")
k = 50
for Tw in (1e-6, 0.07):
    for dt in (0.01, 0.1, 1.0, 100.0):
        s, J = jac(Tw, dt, "centered", 0.5); n = s._n; L = s._Ldown[k]; cols = [k, n + k, 2 * n + k]
        A = J[[k, n + k]][:, cols]; v = np.linalg.svd(A)[2][-1]; v = v / v[0]
        dlev = -J[2 * n + k - 1][cols]                     # row of node k-1: minus the level of the node below it
        dS = -J[2 * n + k][cols] / (2 * L)                # row of node k: its own level cancels; -2 L S_k remains
        e, sl = dlev @ v, dS @ v; eh, sh = dlev[2], dS[2]
        g = [(e + (1 - p) * L * sl) / (e - p * L * sl) for p in (0.5, 0.6, 0.75, 1.0)]
        Js = jac(Tw, dt, "step", 0.5)[1]; w = np.linalg.svd(Js)[2][-1]
        print("%-10g  %-9g  (%.3f, %+.2e, %+.4f)  %+.3e  %+.3e  %+8.2f   %+.3f, %+.2e, %+.3f   | %s | %+.3f" % (
            Tw, dt, v[0], v[1], v[2], e, sl, L * sl / e, eh, sh, L * sh / eh, "  ".join("%+.3f" % x for x in g), w[k - 1] / w[k]), flush=True)
