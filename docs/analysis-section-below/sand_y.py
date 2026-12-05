"""
The sand Y on 2-km nodes with junction="level" against "energy" (a copy of
docs/analysis-junction-level/mobile_smoke.py, run on this branch and on a copy
of 6b1a714; the face below each tributary's end now carries the section below
it under the level rule). The sand Y of
tests/test_dynamic_confluence.py (slope 1.5e-4, 2-km nodes, 1-km junction
gap), unequal tributaries 8,000 + 4,000 m3/s, each head supplied at twice
the load of the 8,000-m3/s tributary at the starting slope (the network's
one Q_s_0), full exchange (Xi 1), banks of widening time 1e-6 yr (as that
file's doubled-supply test); 10 steps of 25 yr, with each rule, defaults
otherwise. Reads: parts per step, the budget of bed material (stored volume
change against supply less outflow, summed over the parts, as that test
does; its tolerance rel 1e-6), and the beds of the two rules against each
other (thalweg, floodplain, width, depth: largest |difference| and where).
Then the same with stability_floor 0.1 and friction_fit 10/3.

Run: PYTHONPATH=src:tests python docs/analysis-section-below/sand_y.py
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-junction-level"))
import test_dynamic_confluence as T     # noqa: E402
import level_cases as LC                # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402

print(__doc__)
print("Provenance:", LC.N.provenance())


def run(junction, **opts):
    rn = T._network(8000.0, 4000.0, 2.0)
    s = EvolvingChannelSolver(rn, T.SAND, Xi=1.0, k_w=T._k_w(1e-6), junction=junction, **opts)
    budget, finish = [0.0], s._finish_step

    def finished():
        finish()
        sec = s._section(s.h, s.z_f - s.z_t, s.b)
        leaving = float(sec["Qc"][s._out] + sec["Qf"][s._out])
        budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - leaving)
    s._finish_step = finished
    v0, parts = s.stored_volume(), []
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(10):
            s.evolve(1, 25 * T.YR)
            parts.append(s.last_substeps)
    dv = s.stored_volume() - v0
    print("  %-6s parts per step %s; stored volume change %.6e m3, supply less outflow %.6e m3, "
          "relative difference %.1e" % (junction, parts, dv, budget[0], abs(dv / budget[0] - 1)))
    return s


for opts in ({}, dict(stability_floor=0.1, friction_fit=10.0 / 3.0)):
    print("\noptions:", opts or "defaults")
    a, b = run("energy", **opts), run("level", **opts)
    x = np.concatenate([np.asarray(a.network.get_segment_field(k, "x")) for k in a._segs])
    seg = np.repeat(np.arange(3), a._lengths)
    for name in ("z_t", "z_f", "b", "h"):
        d = getattr(b, name) - getattr(a, name)
        k = int(np.argmax(np.abs(d)))
        print("  level - energy, %-3s: largest |difference| %.4e (segment %d, x %.0f m); at the "
              "tributaries' last nodes %s; at the trunk's first node %.4e"
              % (name, abs(d[k]), seg[k], x[k], ", ".join("%.4e" % v for v in d[a._trib_end]),
                 d[a._down[a._trib_end][0]]))
    ws = [s.z_t + s.h for s in (a, b)]
    t, m = a._trib_end, a._down[a._trib_end][0]
    print("  water surface at the tributaries' last nodes and the trunk's first: energy %s | %.4f;"
          " level %s | %.4f" % (", ".join("%.4f" % v for v in ws[0][t]), ws[0][m],
                                ", ".join("%.4f" % v for v in ws[1][t]), ws[1][m]))
