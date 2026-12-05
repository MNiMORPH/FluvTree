"""
The whole test suite before and after the scaled depth: the evolving
channel's thalweg, floodplain, width and depth after every call of ``evolve``
(and the depth after every ``solve_flow``) in every test, recorded by
suite_dump_plugin.py in two runs of ``tests/run_tests.py all`` (before: a clean
export of the branch's parent commit; after: the worktree). Prints the number
of records in each, those matched by test and call number, how many of the
matched are equal to the bit, and the largest absolute difference of each
field [m] with the record where it occurs.

    python docs/analysis-scaled-depth/compare_suite_dumps.py <before dir> <after dir>
"""
import glob
import os
import pickle
import sys

import numpy as np


def load(d):
    out = {}
    for p in glob.glob(os.path.join(d, "*.pkl")):
        with open(p, "rb") as f:
            out.update(pickle.load(f))
    return out


before, after = (load(d) for d in sys.argv[1:3])
keys = sorted(set(before) & set(after))
print("records: before %d, after %d, matched %d" % (len(before), len(after), len(keys)))
print("unmatched before: %d, after: %d" % (len(set(before) - set(after)), len(set(after) - set(before))))
same, worst = 0, {}
for k in keys:
    a, b = before[k], after[k]
    identical = True
    for name in a:
        if a[name].shape != b[name].shape:
            identical = False
            worst[name] = max(worst.get(name, (0.0, "")), (np.inf, k + " (shape)"))
            continue
        if a[name].tobytes() != b[name].tobytes():
            identical = False
        d = float(np.max(np.abs(a[name] - b[name]))) if a[name].size else 0.0
        if d > worst.get(name, (-1.0, ""))[0]:
            worst[name] = (d, k)
    same += identical
print("matched records equal to the bit in every field: %d of %d" % (same, len(keys)))
for name in ("thalweg", "floodplain", "width", "depth"):
    if name in worst:
        print("largest |after - before| of %-10s %.3e m   at %s" % (name, worst[name][0], worst[name][1]))
