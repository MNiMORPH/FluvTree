"""
Records, per test, a sha256 of every depth profile that GraduallyVariedFlow
solves or stores, and the largest Froude number among them, for the critical-depth
control (NOTES.md, "Critical-depth control"). Run from the worktree root:

    PYTHONPATH=src python docs/analysis-rock-backwater/record_gvf.py OUT.json [test files]

Without files: every test file that uses GraduallyVariedFlow or its subclass.
"""
import hashlib
import json
import sys

import numpy as np
import pytest

from fluvtree import hydraulics as H

FILES = ["tests/test_backwater.py", "tests/test_compound_backwater.py",
         "tests/test_debord.py", "tests/test_golden_flow.py",
         "tests/test_golden_sobekre.py", "tests/test_rock_backwater.py",
         "tests/test_alluvial_process.py", "tests/test_checkpoint.py"]


class Recorder:
    def __init__(self):
        self.out, self.cur = {}, None
        rec = self
        solve0, store0 = H.GraduallyVariedFlow.solve, H.GraduallyVariedFlow.store

        def solve(self, *a, **k):
            h, eq = solve0(self, *a, **k)
            rec.add(h, eq)
            return h, eq

        def store(self, h, eq):
            rec.add(h, eq)
            return store0(self, h, eq)

        H.GraduallyVariedFlow.solve, H.GraduallyVariedFlow.store = solve, store

    def add(self, h, eq):
        if self.cur is None:
            return
        d = self.out.setdefault(self.cur, {"sha": hashlib.sha256(), "calls": 0,
                                           "fr_max": 0.0, "h": None})
        d["sha"].update(np.ascontiguousarray(h, float).tobytes())
        d["calls"] += 1
        d["fr_max"] = max(d["fr_max"], float(np.nanmax(eq["froude"])))
        d["h"] = np.asarray(h, float).tolist()        # the last profile

    def pytest_runtest_setup(self, item):
        self.cur = item.nodeid

    def pytest_runtest_logreport(self, report):
        if report.when == "call":
            d = self.out.setdefault(report.nodeid, {"sha": hashlib.sha256(),
                                                    "calls": 0, "fr_max": 0.0,
                                                    "h": None})
            d["outcome"] = report.outcome


if __name__ == "__main__":
    out = sys.argv[1]
    files = sys.argv[2:] or FILES
    r = Recorder()
    code = pytest.main(["-q", "-p", "no:warnings", "-p", "no:cacheprovider"] + files,
                       plugins=[r])
    res = {k: dict(sha=v["sha"].hexdigest()[:16], calls=v["calls"],
                   fr_max=v["fr_max"], outcome=v.get("outcome"), h=v["h"])
           for k, v in r.out.items()}
    json.dump(res, open(out, "w"), indent=1)
    print("exit", code, "tests", len(res))
