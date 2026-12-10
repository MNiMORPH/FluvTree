"""The values that the tests of tests/test_backwater_unconfined.py hold to a
tolerance, measured, so that each tolerance can be stated against them.

    PYTHONPATH=src:tests python docs/analysis-backwater-unconfined/measure_tests.py
"""
import warnings

import numpy as np

import test_backwater_unconfined as T
from fluvtree.solvers import FiniteVolumeSolver

warnings.simplefilter("ignore")
YR = T.YR

for river in ("gravel", "sand"):
    closure, Q, S, dx, B = T.RIVERS[river]
    rn, p = T._process(river, "normal")
    s = p.solver
    z = np.concatenate(s._pull_z())
    h, eq = s.hydraulics.solve(z, s._valley_width(z))
    rel = lambda a, b: np.max(np.abs(np.asarray(a) / b - 1))
    rn_n, _ = T._process(river, "normal")
    normal = FiniteVolumeSolver(rn_n, closure, valley_confined=False)
    p.step(10 * YR, nt=3)
    normal.evolve(nt=3, dt=10 * YR)
    print("(i) %-6s rel h %.2e, S_f %.2e, b %.2e, Q_s %.2e; bed vs normal flow "
          "after 3 steps max|dz| %.2e m; h after %.2e"
          % (river, rel(h, closure.channel_depth(S)), rel(eq["S_f"], S),
             rel(eq["b"], closure.channel_width(Q, S)),
             rel(eq["Q_s"], closure.sediment_discharge(Q, S)),
             np.max(np.abs(rn.get_segment_field(0, "z") - rn_n.get_segment_field(0, "z"))),
             rel(rn.get_segment_field(0, "h"), closure.channel_depth(S))))

for river, level, dt, nx in (("gravel", 10.0, 0.05 * YR, 40), ("sand", 12.0, 1 * YR, 80)):
    closure, Q, S, dx, B = T.RIVERS[river]
    rn, p = T._process(river, level, nx=nx)
    s = p.solver
    z0 = rn.get_segment_field(0, "z").copy()
    V0 = s.stored_volume()
    s.evolve(nt=1, dt=dt, tol=1e-9, step_control=False)
    supply, out = s.boundary_fluxes()
    err = (s.stored_volume() - V0) / (dt * (supply - out)) - 1
    h = rn.get_segment_field(0, "h")
    dz = rn.get_segment_field(0, "z") - z0
    b = s.hydraulics.b
    print("(ii) %-6s budget rel error %.2e; out/supply %.3f; dz min %.2e max %.3f m; "
          "h head/h_n %.4f, outlet/h_n %.2f; width rel %.2e; b head/B %.2f, "
          "b outlet/b head %.3f"
          % (river, err, out / supply, dz.min(), dz.max(), h[0] / closure.channel_depth(S),
             h[-1] / closure.channel_depth(S),
             np.max(np.abs(b / T._self_formed_widths(closure, Q, h) - 1)),
             b[0] / B, b[-1] / b[0]))

# (iii) and the rock: run the tests' own bodies with their tolerances loosened
# by printing the values instead
import pytest  # noqa: E402


class loud:
    """pytest.approx that prints the relative error it is asked about."""
    def __init__(self, expected, rel=None, **kw):
        self.expected = expected

    def __eq__(self, obtained):
        print("(iii) Y network budget rel error %.2e"
              % (obtained / self.expected - 1))
        return True


T.pytest.approx = loud
T.test_a_y_network_runs_and_conserves_sediment()
rn_a, a = T._process("sand", 15.0, nx=20)
rn_b, b = T._process("sand", 15.0, nx=20, rock_below=200.0, rock_K=1e-8,
                     floor_scale=0.5)
z0 = rn_a.get_segment_field(0, "z").copy()
a.step(1 * YR, nt=3)
b.step(1 * YR, nt=3)
print("(rock) bed change %.3f m; max|z_a - z_b| %.2e m; max|h_a - h_b| %.2e m"
      % (np.max(np.abs(rn_a.get_segment_field(0, "z") - z0)),
         np.max(np.abs(rn_a.get_segment_field(0, "z") - rn_b.get_segment_field(0, "z"))),
         np.max(np.abs(rn_a.get_segment_field(0, "h") - rn_b.get_segment_field(0, "h")))))
