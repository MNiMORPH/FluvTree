"""
A pytest plugin that records what the golden tests compare with their stored
references: the first argument (the model's values) of every call of
``numpy.testing.assert_allclose`` made during a test, keyed by the test and
the call's order, saved to the file named by the environment variable
``RECORD_GOLDEN``. Run with the sources before and after a change, then
``python record_golden.py <before.npz> <after.npz>`` prints the largest
relative change, |a - b| / max|a|, of each recorded array.

    RECORD_GOLDEN=out.npz PYTHONPATH=<src>:<this dir> python -m pytest -p record_golden <files>
"""

import os
import sys

import numpy as np

_store, _current = {}, [None, 0]


def pytest_configure(config):
    real = np.testing.assert_allclose

    def recording(actual, desired, *a, **k):
        if _current[0] is not None:
            key = "%s#%d" % (_current[0], _current[1])
            _current[1] += 1
            _store[key] = np.array(actual, dtype=float, copy=True)
        return real(actual, desired, *a, **k)
    np.testing.assert_allclose = recording


def pytest_runtest_call(item):
    _current[0], _current[1] = item.nodeid, 0


def pytest_unconfigure(config):
    np.savez(os.environ["RECORD_GOLDEN"], **_store)


if __name__ == "__main__":
    a, b = np.load(sys.argv[1]), np.load(sys.argv[2])
    worst, n = 0.0, 0
    for k in sorted(set(a.files) & set(b.files)):
        if a[k].shape != b[k].shape:
            print("shape differs:", k)
            continue
        scale = np.max(np.abs(a[k])) if a[k].size else 0.0
        rel = np.max(np.abs(a[k] - b[k])) / scale if scale > 0 else 0.0
        n += 1
        if rel > worst:
            worst, where = rel, k
        if rel > 0:
            print("%.2e  %s" % (rel, k))
    print("arrays compared: %d (only before: %d, only after: %d)"
          % (n, len(set(a.files) - set(b.files)), len(set(b.files) - set(a.files))))
    print("largest relative change: %.2e%s" % (worst, ("  (%s)" % where) if worst > 0 else ""))
