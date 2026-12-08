"""Hash of default evolve runs, to show that the cap's switch off leaves results bit for bit:
the Beaver Y (divided and two flows) 3 one-year steps; the light Y one 0.1-yr step (divided with the
fitted weight; two flows modal); the 5-node bankfull fill at +0.1 m, one 0.1-yr step (divided, fit).
Run: python hash_default.py (from this directory; it reads the src of this worktree)."""
import os, sys, hashlib, warnings
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-bed-odd-even"))
warnings.simplefilter("ignore")
import numpy as np
import reach
import beaver_y as BY
YR = 3.15576e7
h = hashlib.sha256()


def add(s):
    for a in (s.z_t, s.z_f, s.h, s.b):
        h.update(np.ascontiguousarray(a).tobytes())


for parts in ("divided", "two"):
    net, s = BY.build(parts)
    s.evolve(3, YR)
    add(s)
for parts in ("divided", "two"):
    net, s = BY.build(parts)
    if parts == "two":
        s.depth_weight = "modal"
    else:
        s._friction_fit = 10.0 / 3.0
    s.evolve(1, 0.1 * YR)
    add(s)
net, s = reach.build(n=5, rise=0.1, fit=10.0 / 3.0)
s.evolve(1, 0.1 * YR)
add(s)
print("sha256 of the default runs:", h.hexdigest())
