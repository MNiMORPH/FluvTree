"""The two test rivers of the stage-2 benchmark, and an independent calculation of
the steady state of the dynamic model.

Gravel: tests/test_evolving_channel.py (D = 0.03 m, Q = 100 m3/s, valley 500 m,
slope 0.005, 101 nodes at 1 km). Sand: tests/test_finite_volume_solver.py
(D = 0.5 mm, n = 0.035, tau_crit_bank = 6 Pa, Q = 12,000 m3/s, slope 1.5e-4,
101 nodes at 2 km), in a valley of 20 km.
"""
import os
import sys
_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(_ROOT, "src"))       # this checkout's own, wherever it stands
sys.path.insert(0, os.path.join(_ROOT, "tests"))
from test_dynamic_against_base import (  # noqa: F401  (one source for both)
    RIVERS, YR, x_bl, load, net, k_w_for_widening_time, base_steady, dynamic_steady)
