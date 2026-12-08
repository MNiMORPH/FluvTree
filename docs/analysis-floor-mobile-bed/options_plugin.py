"""
A pytest plugin for A2: it makes ``stability_floor`` and ``friction_fit`` the
constructor's defaults of ``EvolvingChannelSolver`` for one test run, without
changing the source. The environment variable FLOOR_OPTIONS names the set:
"both" (0.1 and 10/3), "floor" (0.1 alone), "fit" (10/3 alone). An argument
given by a test is kept; a test that sets ``_energy_floor`` or
``_friction_fit`` after construction overrides it as before; ``solve_flow``
sets its own for its solve.
Run: FLOOR_OPTIONS=both PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed \
     python -m pytest -p options_plugin tests/test_x.py
"""
import os

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

SETS = {"both": dict(stability_floor=0.1, friction_fit=10.0 / 3.0),
        "floor": dict(stability_floor=0.1), "fit": dict(friction_fit=10.0 / 3.0)}
CHOSEN = SETS[os.environ["FLOOR_OPTIONS"]]
_init = EvolvingChannelSolver.__init__


def _with_options(self, *args, **kwargs):
    for k, v in CHOSEN.items():
        kwargs.setdefault(k, v)
    _init(self, *args, **kwargs)


EvolvingChannelSolver.__init__ = _with_options


def pytest_report_header(config):
    return "options_plugin: EvolvingChannelSolver defaults %r" % CHOSEN
