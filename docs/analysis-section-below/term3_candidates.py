"""
Term 3 (docs/analysis-zero-discharge-limits/term3_check.py): the face rule
"law" below a wet cell whose upper neighbor's discharge goes to zero. One
gravel reach (tests/test_evolving_channel.py's _net(2.0)), one step of 50 yr
with its discharge, then the nodes above node 5 at f times the discharge and
the others at the whole, the flow alone solved on that bed. Printed: the
channel's load at the face below node i = 5 over node i's own (``_faces``
against ``_section``), for each form named on the command line:
  present   the solver as it stands (run on a copy of 6b1a714 for the form
            before this work)
  bounded   ``_face_ratio = "bounded"`` (each ratio of two cells as twice the
            one over their sum)
The form of this branch (the step from the cell above by q = Q_u / Q_i) is
"present" when run on this branch.

Run: PYTHONPATH=src:tests python docs/analysis-section-below/term3_candidates.py <label> present|bounded
"""
import sys
import warnings

import numpy as np

from test_evolving_channel import _net, GRAVEL, K_W_FAST, YR
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

print(__doc__)


def solver(net, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST, **kw)


label, form = sys.argv[1], sys.argv[2]
s0 = solver(_net(2.0))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    s0.evolve(1, 50 * YR)
Q0 = float(s0._Qn[0])
i = 5
row = []
for f in (1.0, 1e-3, 1e-6, 1e-9, 1e-12, 0.0):
    net = _net(2.0)
    for name in ("z", "thalweg", "b", "h"):
        net.set_segment_field(0, name, np.asarray(s0.network.get_segment_field(0, name)).copy())
    Q = np.full(s0._n, Q0)
    Q[:i] *= f
    net.set_segment_field(0, "Q", Q)
    s = solver(net, resume=True)
    if form == "bounded":
        s._face_ratio = "bounded"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h, ok = s._flow_only(tol=1e-13, max_iter=400)
    H = s.z_f - s.z_t
    sec = s._section(h, H, s.b)
    sf, _ = s._faces(h, H, s.b, sec, s._face_slope(s.z_t, sec))
    row.append("%g: %.4g" % (f, sf["Qc"][i] / sec["Qc"][i]))
print("%-8s %-8s Qc_face / Qc_i at f = %s" % (label, form, ", ".join(row)))
