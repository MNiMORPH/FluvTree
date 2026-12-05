"""
Trial: the floor's offset D zero at the node's depth of the part before
(``_floor_anchor_rule = "last"`` of EvolvingChannelSolver), for every solver of
a test run (``-p anchor_last``, this directory on PYTHONPATH). In a solve of
the flow alone the solve is repeated from its own answer (``_flow_only``).
"""


def pytest_configure(config):
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as S
    init = S.__init__

    def __init__(self, *args, **kwargs):
        init(self, *args, **kwargs)
        self._floor_anchor_rule = "last"
    S.__init__ = __init__


def pytest_report_header(config):
    return "anchor_last plugin: the floor's offset zero at the depth of the part before"
