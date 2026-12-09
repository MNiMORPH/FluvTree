"""Sediment continuity at confluences: in a network that has reached steady state,
each river carries exactly the sum of the channel-head supplies above it. Five
rivers, two confluences (rivers 1 + 2 -> 3, 3 + 4 -> 5), unequal supplies."""
import numpy as np

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import GravelBed, build_network

YR = 3.15576e7
UP, DOWN = [[], [], [0, 1], [], [2, 3]], [[2], [2], [4], [4], []]
N, DX, SLOPE, B, D = 10, 100.0, 1e-2, 20.0, 0.01
Q = [10.0, 10.0, 20.0, 10.0, 30.0]
SUPPLY = {0: 1.0, 1: 2.0, 3: 3.0}           # in units of river 1's initial flux


def test_steady_flux_sums_the_supplies_above_each_river():
    x0 = [0.0, 0.0, N * DX, N * DX, 2 * N * DX]
    x = [x0[s] + DX * np.arange(N) for s in range(5)]
    x_bl = 3 * N * DX
    rn = build_network(UP, DOWN, x=x, z=[SLOPE * (x_bl - xi) for xi in x],
                       Q=[np.full(N, q) for q in Q], B=[np.full(N, 10 * B) for _ in range(5)],
                       x_bl=x_bl, z_bl=0.0, Q_s_0=0.0)
    q1 = float(GravelClosure(D=D, hydraulic_radius=False)
               .sediment_discharge_fixed_width(Q[0], SLOPE, B, 1.0))
    for s, f in SUPPLY.items():
        rn.set_Q_s_0(f * q1, head=s)
    for s in range(5):
        rn.set_segment_field(s, "b_engineered", np.full(N, B))
    p = GravelBed(rn, D=D, valley_confined=True, hydraulic_radius=False)
    assert q1 > 0                              # gravel moves on the initial slope
    for _ in range(200):
        p.step(dt=1.0 * YR, nt=1)
    st = p.solver.face_state()
    seg_of_node = np.repeat(np.arange(5), N)
    above = {0: 1.0, 1: 2.0, 2: 3.0, 3: 3.0, 4: 6.0}
    for s, k in above.items():
        F = st["Q_s"][seg_of_node[st["upstream_node"]] == s]
        np.testing.assert_allclose(F, k * q1, rtol=1e-6)
