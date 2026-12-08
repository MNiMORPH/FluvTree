"""Put ``src/`` on sys.path so ``import fluvtree`` resolves during test collection
without an editable install (src-layout). ``pip install -e .`` is the production
path; this keeps a bare ``pytest`` working in a fresh checkout."""

import os
import sys

_SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "src")
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)


def pytest_configure(config):
    # The GRLP and SRLP comparisons run with valley_confined=False on purpose; the
    # warning that goes with it is tested once, in tests/test_alluvial_process.py.
    config.addinivalue_line(
        "filterwarnings",
        "ignore:valley_confined=False:UserWarning")
