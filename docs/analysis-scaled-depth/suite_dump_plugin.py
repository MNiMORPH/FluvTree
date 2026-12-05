"""
A pytest plugin that records the evolving channel's state after every call of
``evolve`` and ``solve_flow`` in the tests that are run: thalweg, floodplain,
width and depth, keyed by the test's node id and the call's number within the
test. Written at the end of the session to $SCALED_DEPTH_DUMP/<pid>.pkl. Used
to compare the whole suite before and after the scaled depth
(compare_suite_dumps.py). Load with

    PYTHONPATH=docs/analysis-scaled-depth PYTEST_ADDOPTS="-p suite_dump_plugin" \
    SCALED_DEPTH_DUMP=<dir> python tests/run_tests.py all
"""

import os
import pickle

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

STORE, COUNT = {}, {}


def _record(s):
    test = os.environ.get("PYTEST_CURRENT_TEST", "?").rsplit(" (", 1)[0]
    k = COUNT[test] = COUNT.get(test, 0) + 1
    STORE["%s|%d" % (test, k)] = {name: np.array(getattr(s, attr), float).copy() for name, attr in
                                  (("thalweg", "z_t"), ("floodplain", "z_f"), ("width", "b"),
                                   ("depth", "h"))}


_evolve, _solve_flow = EvolvingChannelSolver.evolve, EvolvingChannelSolver.solve_flow


def evolve(self, *a, **k):
    out = _evolve(self, *a, **k)
    _record(self)
    return out


def solve_flow(self, *a, **k):
    out = _solve_flow(self, *a, **k)
    test = os.environ.get("PYTEST_CURRENT_TEST", "?").rsplit(" (", 1)[0]
    k2 = COUNT[test] = COUNT.get(test, 0) + 1
    STORE["%s|%d" % (test, k2)] = {"depth": np.array(out["h"], float).copy()}
    return out


EvolvingChannelSolver.evolve, EvolvingChannelSolver.solve_flow = evolve, solve_flow


def pytest_sessionfinish(session, exitstatus):
    d = os.environ.get("SCALED_DEPTH_DUMP")
    if d and STORE:
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "%d.pkl" % os.getpid()), "wb") as f:
            pickle.dump(STORE, f)
