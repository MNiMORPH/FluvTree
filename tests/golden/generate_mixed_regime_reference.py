"""
Collect the mixed-regime reference profiles of the fixed-bed trial
(docs/analysis-partial-inertia) into one golden reference for the flow of the
evolving-channel solver through critical flow (``mixed_regime_reference.npz``).

Fixed, re-runnable code. It computes nothing: it copies profiles already
stored in the repository and records the sha256 of every file it read:

    python tests/golden/generate_mixed_regime_reference.py

The reference is NOT an outside model. It is the function ``reference`` of
docs/analysis-partial-inertia/fixed_bed.py: steady flow in a rectangular
channel (width 100 m, 100 m3/s, friction of ``GravelClosure(D=0.03)``, banks
30 m high so that the flow stays in the channel, g = 9.805) on nodes 2 m apart,
by the method of HEC-RAS for mixed flow: the subcritical branch by the
standard step from downstream, held at critical depth where it has no
solution; the supercritical branch by the standard step from upstream and
from every critical control; at each node the branch of the greater specific
force. It uses the solver's own section (friction slope and specific energy,
all of the velocity head) and none of its energy equation.

Three beds 20 km long with their break at 10 km: ``uniform`` (slope 0.02,
Froude number 1.28), ``break`` (0.002 then 0.02: through critical depth at the
break), ``jump`` (0.02 then 0.002: a hydraulic jump). Stored here: the depth at
nodes every 100 m (``x``; a test on coarser nodes takes every tenth).
"""

import datetime
import hashlib
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "docs", "analysis-partial-inertia", "reference")
LENGTH, DX = 20000.0, 100.0

x = np.arange(0.0, LENGTH - 0.5 * DX, DX)
out = {"x": x, "length": LENGTH, "x_break": 0.5 * LENGTH,
       "Q": 100.0, "b": 100.0, "bank": 30.0, "g": 9.805, "D": 0.03}
slopes = {"uniform": (0.02, 0.02), "break": (0.002, 0.02), "jump": (0.02, 0.002)}
prov = []
for bed in ("uniform", "break", "jump"):
    path = os.path.join(SRC, "ref_%s_%g.npz" % (bed, LENGTH))
    with open(path, "rb") as f:
        prov.append("%s sha256 %s" % (os.path.basename(path), hashlib.sha256(f.read()).hexdigest()))
    d = np.load(path)
    k = np.searchsorted(d["xr"], x)
    assert np.array_equal(d["xr"][k], x)
    out["depth_" + bed] = d["hr"][k]
    out["jumps_" + bed] = d["jumps"]
    out["slopes_" + bed] = np.array(slopes[bed])
out["provenance_source"] = "docs/analysis-partial-inertia/fixed_bed.py, function reference (2-m nodes); not an outside model"
out["provenance_files"] = np.array(prov)
out["provenance_generated"] = datetime.date.today().isoformat()
np.savez(os.path.join(HERE, "mixed_regime_reference.npz"), **out)
for bed in slopes:
    print(bed, "depth %.4f to %.4f m; jumps at" % (out["depth_" + bed].min(), out["depth_" + bed].max()), out["jumps_" + bed])
