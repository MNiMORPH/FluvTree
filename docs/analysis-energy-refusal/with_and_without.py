"""
The refusal of a state whose energy line rises across a face (`_system`
returned no residual where the energy slope between two nodes was not
positive; the solve then took a shorter step), switched off: what it changes.

Three mobile-bed runs of the evolving-channel solver, each made twice from
the same start: as the solver stands (run with the argument "write" before
the refusal was removed, and again after), and compared.
  gravel  tests/test_evolving_channel.py's river at twice the supply, width on
          its own law (Xi 0.1, k_w 4.88e-4), 20 steps of 50 yr
  sand    tests/test_dynamic_against_base.py's sand river at twice the supply,
          width on its own law (Xi 0.1), 20 steps of 5 yr
  Y       tests/test_dynamic_confluence.py's sand Y (two tributaries of 6,000
          m3/s into a trunk), supply doubled, 10 steps of 25 yr
Printed per run: the number of calls of `_system`; the number of those in
which some face's energy slope was not positive (counted here by wrapping
`_face_slope`; "write" only, where the refusal still stood); the parts the
steps were taken in; and with "compare" the largest absolute difference of
thalweg, floodplain and width from the stored run [m].
Run: PYTHONPATH=src:tests python docs/analysis-energy-refusal/with_and_without.py write|compare
"""
import os, sys, warnings
import numpy as np
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc

warnings.simplefilter("ignore")
mode = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
print(__doc__)


def runs():
    yield "gravel", EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST), 20, 50 * E.YR
    r = D.RIVERS["sand"]
    yield "sand", EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                        k_w=D.k_w_for_widening_time(r, 0.07)), 20, 5 * D.YR
    yield "Y", EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1, k_w=Yc._k_w(0.07)), 10, 25 * D.YR


for name, s, nt, dt in runs():
    count = {"calls": 0, "rising": 0}
    slope = s._face_slope

    def counted(zt, sec, slope=slope, count=count):
        out = slope(zt, sec)
        count["calls"] += 1
        count["rising"] += int(not np.all(out > 0))
        return out
    s._face_slope = counted
    parts = 0
    for _ in range(nt):
        s.evolve(1, dt)
        parts += s.last_substeps
    state = dict(zt=s.z_t, zf=s.z_f, b=s.b)
    path = os.path.join(HERE, "run_%s.npz" % name)
    line = "%-6s calls of _system %5d; with a rising energy line %4d; %d steps in %d parts" % (
        name, count["calls"], count["rising"], nt, parts)
    if mode == "write":
        np.savez(path, **state)
    else:
        with np.load(path) as f:
            line += "; largest difference from the stored run: thalweg %.2e, floodplain %.2e, width %.2e m" % tuple(
                np.max(np.abs(state[k] - f[k])) for k in ("zt", "zf", "b"))
    print(line, flush=True)
