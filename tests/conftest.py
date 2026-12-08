"""
Two tiers of tests, and which width mode of the evolving channel a test runs.

    pytest                    # the default tier: unit-like tests, each a few seconds
    pytest --tier long        # the long tier alone: whole runs, marked @pytest.mark.long
    pytest --tier all         # both
    pytest tests/test_x.py::test_y   # a test named by its id runs whatever its tier

The long tier holds the integration runs (multi-year evolves, comparisons with
the base models and stored references) and is run rarely: before a push, and
before a merge to main. A test goes there by the marker ``long`` (registered in
pyproject.toml); the mechanism it checks has, where one could be written, a
unit-like test of its own in the default tier.

The width mode, and a way to run one mode alone:

    pytest --width fixed      # leave out the tests that run the width on its law alone
    pytest --width dynamic    # leave out the tests that run a held width alone
    python tests/run_tests.py --width fixed [subsets ...]

``width_modes.json`` (beside this file) holds, for every test that builds an
``EvolvingChannelSolver``, the modes it builds: ["fixed"], ["dynamic"] or
both. A test that builds none (closures, the older solvers, the network) is
not in the file and runs under either choice, as does a test that the file
does not know yet. To write the file again after tests are added or changed:

    FLUVTREE_WIDTH_RECORD=/tmp/width.jsonl python tests/run_tests.py
    python tests/conftest.py /tmp/width.jsonl

The record is what each test did when it ran (the solver's ``width`` after
its constructor), not what its name says.
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MODES = os.path.join(HERE, "width_modes.json")
_RECORD = os.environ.get("FLUVTREE_WIDTH_RECORD")
_current = [None]


def _key(nodeid):
    """A test's id from the tests directory on, whatever directory pytest ran in."""
    return nodeid.split("tests/", 1)[-1]


def pytest_addoption(parser):
    parser.addoption("--width", choices=("fixed", "dynamic"), default=None,
                     help="run the tests of this width mode of the evolving channel, "
                          "and those that build no evolving channel")
    parser.addoption("--tier", choices=("default", "long", "all"), default="default",
                     help="default: the unit-like tests, leaving out those marked long "
                          "(whole runs, rarely run: before a push or a merge to main); "
                          "long: those alone; all: both")


def _deselect(config, items, keep_it):
    keep, out = [], []
    for item in items:
        (keep if keep_it(item) else out).append(item)
    if out:
        config.hook.pytest_deselected(items=out)
        items[:] = keep


def pytest_collection_modifyitems(config, items):
    tier = config.getoption("--tier")
    if tier == "default" and any("::" in a for a in config.args):
        tier = "all"                       # a test asked for by name runs, whatever its tier
    if tier != "all":
        _deselect(config, items,
                  lambda item: (item.get_closest_marker("long") is not None) == (tier == "long"))
    want = config.getoption("--width")
    if want is None:
        return
    with open(MODES) as f:
        modes = json.load(f)

    def wanted(item):
        m = modes.get(_key(item.nodeid))
        return m is None or want in m
    _deselect(config, items, wanted)


def pytest_configure(config):
    if not _RECORD:
        return
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as S
    init = S.__init__

    def __init__(self, *args, **kwargs):
        init(self, *args, **kwargs)
        if _current[0] is not None:
            with open(_RECORD, "a") as f:
                f.write(json.dumps([_current[0], self.width]) + "\n")
    S.__init__ = __init__


def pytest_runtest_setup(item):
    _current[0] = _key(item.nodeid)


def pytest_runtest_teardown(item):
    _current[0] = None


if __name__ == "__main__":
    found = {}
    with open(sys.argv[1]) as f:
        for line in f:
            test, width = json.loads(line)
            found.setdefault(test, set()).add(width)
    with open(MODES, "w") as f:
        json.dump({k: sorted(v) for k, v in sorted(found.items())}, f, indent=0)
        f.write("\n")
    count = {}
    for v in found.values():
        count["+".join(sorted(v))] = count.get("+".join(sorted(v)), 0) + 1
    print("%d tests build an evolving channel: %s" % (len(found), count))
