"""Each new floor test under its fault: (1) the quadrature split at critical depth alone (the "exact"
corner); (2) no least point in the over-bank scan (the 61 log depths alone); (3) no over-bank scan."""
import sys, subprocess
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
fault = sys.argv[1] if len(sys.argv) > 1 else None
if fault == "corner":
    orig = E._floor_kink_section
    E._floor_kink_section = lambda self, *a: orig(self, *a)[:1]
elif fault == "least":
    orig_g = E._floor_grid
    E._floor_grid = lambda self, hc, Hp, f=None: orig_g(self, hc, Hp, None)
import pytest
sys.exit(pytest.main(["-q", "test_floor_section_length.py", "-p", "no:cacheprovider"]))
