"""pytest plugin for the bite check: no warnings about the heads or the
junctions (``_check_reach`` does nothing)."""
from fluvtree.solvers.base import LongProfileSolver

LongProfileSolver._check_reach = lambda self: None
