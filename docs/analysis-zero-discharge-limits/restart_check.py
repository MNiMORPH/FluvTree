"""
Job B: the finite-volume and diffusion solvers after a change that their time
integrator did not make. Run with the sources before the restart (2726f1f)
and after it; each run writes its numbers to a file, ``compare`` prints them
side by side.

1. Creep of a dry branch: the sand confluence of
   tests/test_discharge_each_step.py (tributaries 500 and 300 m3/s, slope
   2e-4, valley 1500 m, head slopes 3e-4), two steps of 50 yr, then tributary
   1 at no discharge (the trunk 500) for five steps: the largest change of
   tributary 1's bed in each step.
2. A doubled discharge: the gravel reach of that file (10 km, 50 m3/s, head
   slope 1e-3), one step of 200 yr, the discharge of its lower half doubled
   (as by a tributary's water, ``_inflow``; doubling it everywhere under a
   held head slope leaves this reach at grade), three more: the bed after
   each step following the change.

    PYTHONPATH=<src>:<tests> python restart_check.py run <out.npz>
    python restart_check.py compare <before.npz> <after.npz>
"""

import sys
import warnings

import numpy as np


def runs():
    from test_discharge_each_step import (_confluence, _tributary_at, _reach, _inflow,
                                          SOLVERS, YR)
    from fluvtree.closures.sand import SandClosure
    from fluvtree.solvers import FiniteVolumeSolver
    from fluvtree.solvers.diffusion import DiffusionSolver
    sand = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    out = {}
    warnings.simplefilter("ignore")
    for name, make in (("finite-volume", FiniteVolumeSolver), ("diffusion", DiffusionSolver)):
        net = _confluence(Q1=300.0, Q0=500.0, S=2e-4, B=1500.0, S_head=3e-4)
        s = make(net, sand)
        s.evolve(2, 50 * YR)
        _tributary_at(net, 0.0, Q1=300.0, Q0=500.0)
        moves = []
        for _ in range(5):
            z = np.asarray(net.get_segment_field(1, "z")).copy()
            s.evolve(1, 50 * YR)
            moves.append(np.max(np.abs(np.asarray(net.get_segment_field(1, "z")) - z)))
        out["creep_" + name] = np.array(moves)
        net = _reach(S0=1e-3)
        s = SOLVERS[name](net)
        s.evolve(1, 200 * YR)
        _inflow(net)
        beds = []
        for _ in range(3):
            s.evolve(1, 200 * YR)
            beds.append(np.asarray(net.get_segment_field(0, "z")).copy())
        out["doubled_" + name] = np.array(beds)
    return out


if __name__ == "__main__":
    if sys.argv[1] == "run":
        np.savez(sys.argv[2], **runs())
    else:
        a, b = np.load(sys.argv[2]), np.load(sys.argv[3])
        for name in ("finite-volume", "diffusion"):
            k = "creep_" + name
            print("%s, dry tributary: largest change of its bed in each of five steps [m]" % name)
            print("  before: " + "  ".join("%.4e" % v for v in a[k]))
            print("  after:  " + "  ".join("%.4e" % v for v in b[k]))
            k = "doubled_" + name
            print("%s, discharge of the lower half doubled: after it, step 1, 2, 3" % name)
            for i in range(3):
                d = b[k][i] - a[k][i]
                j = np.argmax(np.abs(d))
                print("  step %d: largest |after - before| %.4e m at node %d (bed there before %.4f, after %.4f m)"
                      % (i + 1, np.max(np.abs(d)), j, a[k][i][j], b[k][i][j]))
