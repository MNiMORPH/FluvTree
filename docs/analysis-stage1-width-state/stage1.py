"""Stage 1 of docs/PLAN-dynamic-width-build.md: the width as a state in the
evolving-channel solver. Numbers for the stage report.

River: the gravel test river of tests/test_evolving_channel.py (D = 0.03 m,
Q = 100 m3/s, valley 500 m, slope 0.005, 101 nodes at 1 km). Base model for the
comparison: FiniteVolumeSolver (normal flow, the closure's equilibrium width),
on backward Euler. Steps of 250 yr, eight of them.
Columns of part A: supply factor; k_w [m/(Pa s)]; largest difference between the
dynamic model's floodplain and the base model's bed [m]; the base model's bed
change at the head [m]; range over the nodes of dynamic width / base width;
range of bank height / flow depth; Newton iterations per step.
"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/tests')
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
from fluvtree.solvers import FiniteVolumeSolver

YR, G = T.YR, T.GRAVEL
b_c = float(G.channel_width(T.Q, T.S0))
print("A. full exchange (Xi = 1, k_n = 8 Xi) against the base model, as widening gets faster")
for f in (2.0, 0.5):
    for k_w in (4.88e-4, 1e-2, 1e-1, 1.0):
        rn, rn1 = T._net(f), T._net(f)
        s, base = E(rn, G, Xi=1.0, k_w=k_w), FiniteVolumeSolver(rn1, G)
        its = []
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for _ in range(8):
                s.evolve(1, 250 * YR); its.append(s.last_iterations)
                base._zold2 = None; base.evolve(nt=1, dt=250 * YR, step_control=False)
        z1, b1 = rn1.get_segment_field(0, "z"), rn1.get_segment_field(0, "b")
        H = s.z_f - s.z_t
        print(f" x{f} k_w={k_w:<8g} |z_f - z_base| max {np.abs(s.z_f - z1).max():7.3f} m of "
              f"{abs(z1[0] - T.S0 * T.X_BL):5.1f}; b/b_base {np.min(s.b / b1):.4f}..{np.max(s.b / b1):.4f}; "
              f"H/h {np.min(H / s.h):.4f}..{np.max(H / s.h):.4f}; iterations {its}; warnings {len(caught)}")

print("\nB. the initial channel: width law's equilibrium / closure's width, and what it carries / the closure's load")
for Xi, k_w in ((1.0, 4.88e-4), (0.15, 4.88e-4), (0.0545, 4.88e-4), (0.0344, 4.88e-4), (0.004, 4.88e-4),
                (0.0545, 1e-2), (0.0545, 1.659e-6)):
    try:
        s = E(T._net(), G, Xi=Xi, k_w=k_w)
        print(f" Xi={Xi:<7} k_w={k_w:<9g} b/closure {s.b[0] / b_c:.5f}; carried/closure load {s.boundary_fluxes()[1] / T.QS_EQ:.5f}")
    except ValueError as e:
        print(f" Xi={Xi:<7} k_w={k_w:<9g} refused: {str(e)[:52]}")
