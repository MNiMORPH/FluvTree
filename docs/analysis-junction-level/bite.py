"""
Item 6: each test of tests/test_junction_level.py run (0) as it is, (1) with
the option off (every EvolvingChannelSolver built with junction="energy",
whatever it is given) and (2) with the new terms removed (junction="level"
kept, but the section below each tributary's last node gives nothing: its
part of the row and its derivatives zero, and the weight of that reach left
as _fitted_weight forms it from the trunk's node). A test that bites fails
in (1) or (2). The patches are applied in this process only, through a pytest
plugin; the source is not edited.

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/bite.py
"""
import os
import sys

import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
MODE = sys.argv[1] if len(sys.argv) > 1 else None


class Patch:
    def __init__(self, mode):
        self.mode = mode
        self.results = {}

    def pytest_configure(self, config):
        from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as S
        if self.mode == "off":
            init = S.__init__

            def forced(self, *a, **k):
                k["junction"] = "energy"
                init(self, *a, **k)
            S.__init__ = forced
        elif self.mode == "removed":
            rows = S._junction_rows

            def none(self, *a, **k):
                t, part, der = rows(self, *a, **k)
                return t, 0.0 * part, None if der is None else {q: 0.0 * v for q, v in der.items()}
            S._junction_rows = none
            below = S._junction_below
            S._junction_below = lambda self, h, H, b, fitted=None: below(self, h, H, b)

    def pytest_runtest_logreport(self, report):
        if report.when == "call" or report.outcome == "failed":
            self.results[report.nodeid.split("::")[-1]] = report.outcome


if MODE:
    p = Patch(MODE)
    pytest.main(["-q", "-p", "no:cacheprovider", os.path.join(ROOT, "tests", "test_junction_level.py")],
                plugins=[p])
    for k, v in p.results.items():
        print("RESULT", MODE, k, v)
else:
    import subprocess
    print(__doc__)
    table = {}
    for mode in ("as-is", "off", "removed"):
        out = subprocess.run([sys.executable, __file__, mode], capture_output=True, text=True,
                             cwd=ROOT, env=os.environ).stdout
        for line in out.splitlines():
            if line.startswith("RESULT"):
                _, m, name, res = line.split(" ", 3)
                table.setdefault(name, {})[m] = res
    print("%-80s %-7s %-7s %-7s" % ("test", "as-is", "off", "removed"))
    for name, r in table.items():
        print("%-80s %-7s %-7s %-7s" % (name, r.get("as-is"), r.get("off"), r.get("removed")))
