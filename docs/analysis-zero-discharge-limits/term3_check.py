"""
Term 3: the face rule "law" next to a cell whose discharge falls to zero. One
gravel reach (tests/test_evolving_channel.py's ``_net(2.0)``),
one step of 50 yr with its discharge, then the nodes above node 5 at f times the
discharge and the others at the whole (water joining along the reach),
the flow alone solved on that bed by a solver that takes up the state. At the
face below node i = 5 (the first with the whole discharge; node u = 4 above it
at f), the carried hydraulic radius and slope against node i's own, and the
channel's load at the face (``_faces``) against node i's own (``_section``);
with the floor ``_face_log_floor`` as it is (1e-12) and at 1e-24, to show
where the result is set by the floor and not by the discharge; and, for
comparison, with ``_face_ratio = "bounded"`` (each ratio as twice the one over
the sum of the two; the default carries the width alone so), floor 1e-12. The
columns R_face and S_face/S_i are recomputed here as the rule "power" carries
them (kappa 0, no fitted weight: exponents 1/4); Qc_face is the solver's.

    PYTHONPATH=src:tests python term3_check.py
"""

import warnings

import numpy as np

from test_evolving_channel import _net, GRAVEL, K_W_FAST, YR
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


def solver(net, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST, **kw)


s0 = solver(_net(2.0))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    s0.evolve(1, 50 * YR)
Q0 = float(s0._Qn[0])
i, u = 5, 4
print("face below node %d; node %d above it at f times %.0f m3/s, node %d and below at the whole"
      % (i, u, Q0, i))
print("%-7s %-6s | %-10s %-10s %-10s | %-10s %-10s | %-10s %-10s %-10s"
      % ("f", "floor", "R_u", "R_i", "R_face", "S_u", "S_face/S_i", "Qc_i", "Qc_face", "ratio"))
for f in (1.0, 1e-3, 1e-6, 1e-9, 1e-12, 0.0):
    net = _net(2.0)
    for name in ("z", "thalweg", "b", "h"):
        net.set_segment_field(0, name, np.asarray(s0.network.get_segment_field(0, name)).copy())
    Q = np.full(s0._n, Q0)
    Q[:i] *= f
    net.set_segment_field(0, "Q", Q)
    s = solver(net, resume=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h, ok = s._flow_only(tol=1e-13, max_iter=400)
    H = s.z_f - s.z_t
    sec = s._section(h, H, s.b)
    Sf = s._face_slope(s.z_t, sec)
    for floor, rule in ((1e-12, "bounded_width"), (1e-24, "bounded_width"), (1e-12, "bounded")):
        s._face_log_floor, s._face_ratio = floor, rule
        with np.errstate(all="raise", under="ignore"):
            sf, _ = s._faces(h, H, s.b, sec, Sf)
        # the carried radius and slope, recomputed from the cells as the rule
        # "power" carries them (kappa = 0, no fitted weight: exponents 1/4)
        e = floor
        R, S = sec["Rc"], sec["S_channel"]
        RF = R[i] * ((R[i] + e) / (R[u] + e)) ** 0.25 * ((R[i + 1] + e) / (R[i] + e)) ** 0.25
        SF = S[i] * ((S[i] + e) / (S[u] + e)) ** 0.25 * ((S[i + 1] + e) / (S[i] + e)) ** 0.25
        print("%-7g %-6s | %-10.3e %-10.3e %-10.3e | %-10.3e %-10.3e | %-10.3e %-10.3e %-10.3e"
              % (f, ("%g" % floor) if rule != "bounded" else "bnd", R[u], R[i], RF, S[u], SF / S[i], sec["Qc"][i], sf["Qc"][i],
                 sf["Qc"][i] / sec["Qc"][i]))
