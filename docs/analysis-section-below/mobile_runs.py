"""
Three mobile-bed runs with discharge everywhere and the default junction
rule (those of docs/analysis-energy-refusal/with_and_without.py):
  gravel  tests/test_evolving_channel.py's river at twice the supply, width on
          its own law (Xi 0.1, k_w 4.88e-4), 20 steps of 50 yr
  sand    tests/test_dynamic_against_base.py's sand river at twice the supply
          (Xi 0.1), 20 steps of 5 yr
  Y       tests/test_dynamic_confluence.py's sand Y (6,000 + 6,000 m3/s),
          supply doubled, 10 steps of 25 yr
Each is run as the solver stands, with the private attributes given after
the label as name=value (e.g. _face_ratio=bounded), and stored as
runs_<label>/<run>.npz (thalweg zt, floodplain zf, width b, depth h [m]).
"compare A B" prints, per run, the largest |A - B| of each field [m] and
whether the two are identical to the bit; and the parts the steps took.

Run: PYTHONPATH=src:tests python docs/analysis-section-below/mobile_runs.py run <label> [name=value ...]
     python docs/analysis-section-below/mobile_runs.py compare <dir A> <dir B>
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
print(__doc__)
mode = sys.argv[1]
if mode == "compare":
    A, B = sys.argv[2], sys.argv[3]
    for name in ("gravel", "sand", "Y"):
        a, b = np.load(os.path.join(A, name + ".npz")), np.load(os.path.join(B, name + ".npz"))
        same = all(np.array_equal(a[k], b[k]) for k in ("zt", "zf", "b", "h"))
        print("%-6s identical to the bit: %s; largest |difference| thalweg %.2e, floodplain %.2e, "
              "width %.2e, depth %.2e m; parts %d and %d"
              % (name, same, *(np.max(np.abs(a[k] - b[k])) for k in ("zt", "zf", "b", "h")),
                 int(a["parts"]), int(b["parts"])))
    sys.exit()

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver   # noqa: E402
import test_evolving_channel as E                                     # noqa: E402
import test_dynamic_against_base as D                                 # noqa: E402
import test_dynamic_confluence as Yc                                  # noqa: E402

warnings.simplefilter("ignore")
label = sys.argv[2]
opts = {}
for a in sys.argv[3:]:
    k, v = a.split("=")
    try:
        v = float(v)
    except ValueError:
        pass
    opts[k] = v
out = os.path.join(HERE, "runs_" + label)
os.makedirs(out, exist_ok=True)
print("label", label, "options", opts)


def runs():
    yield "gravel", EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST), 20, 50 * E.YR
    r = D.RIVERS["sand"]
    yield "sand", EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                        k_w=D.k_w_for_widening_time(r, 0.07)), 20, 5 * D.YR
    yield "Y", EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                     k_w=Yc._k_w(0.07)), 10, 25 * D.YR


for name, s, nt, dt in runs():
    for k, v in opts.items():
        setattr(s, k, v)
    parts = 0
    for _ in range(nt):
        s.evolve(1, dt)
        parts += s.last_substeps
    np.savez(os.path.join(out, name + ".npz"), zt=s.z_t, zf=s.z_f, b=s.b, h=s.h, parts=parts)
    print(name, "%d steps in %d parts" % (nt, parts), flush=True)
