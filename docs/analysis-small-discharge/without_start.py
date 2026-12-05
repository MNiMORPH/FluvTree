"""pytest plugin: the evolving channel without the start of a step from the
flow alone (``_start_flow`` does nothing: the solver before this change).

    PYTHONPATH=src:docs/analysis-small-discharge python -m pytest -p without_start tests/test_small_discharge.py
"""
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

EvolvingChannelSolver._start_flow = lambda self, tol: None
