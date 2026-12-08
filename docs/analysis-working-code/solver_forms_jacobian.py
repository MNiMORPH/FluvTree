"""Jacobian of the solver against central differences, block by block, for each
energy form and face rule (trial options of 2026-12-02), on the sand backwater's
state at 2.75 yr (backwater_return_states.npz, state 11), step 0.25 yr; and the
flow-only solve's drops of the energy line below nodes 94 to 99 [m] per form.
Printed: largest |J - difference| over the largest |J| entry of each block
(rows: whole cell, floodplain, energy; columns: z_t, z_f, h).
Run: PYTHONPATH=../../src python solver_forms_jacobian.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
r = RIVERS["sand"]; c = r["c"]; X = r["X"]; st = np.load("backwater_return_states.npz")
def make():
    rn = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                       B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=float(st["Qs"]))
    s = EvolvingChannelSolver(rn, c, Xi=0.1, k_w=k_w_for_widening_time(r, 0.07), water_level=3.0)
    s.z_t, s.z_f, s.h, s.b = (st["%s_11" % nm].copy() for nm in ("z_t", "z_f", "h", "b"))
    s._closed = np.zeros(s._n, bool); s._closed_fixed = s._closed.copy(); return s
print(__doc__)
for form, wb, rule, au in (("centered", 1, "section", 0.5), ("step", 1, "section", 0.5), ("blend", 1.0, "section", 0.5),
                           ("step", 1, "section", 0.75), ("step", 1, "centers", 0.75), ("blend", 0.5, "centers", 0.75),
                           ("step", 1, "upwind2", -1.0), ("step", 1, "upwind2", 0.0), ("step", 1, "upwind2", "van_albada")):
    s = make(); n = s._n; s._energy_form, s._energy_blend, s._face_rule = form, wb, rule
    if rule == "upwind2":       # the last entry is kappa, or the limiter
        if isinstance(au, str): s._face_limiter = au; au = float("nan")
        else: s._face_kappa = au
    else: s._face_upwind = au
    dt = 0.25 * YR; old = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
    h, ok = s._flow_only(); s.h = h if ok else s.h
    q = s._section(s.h, s.z_f - s.z_t, s.b); lev = s.z_t + q["E"]; dr = lev[:-1] - lev[1:]
    u0 = np.concatenate([s.z_t, s.z_f, s.h])
    def F(u):
        return s._reduced(u[:n], u[n:2*n], u[2*n:], s.b.copy(), old, dt, False)[0]
    res, b, J = s._reduced(u0[:n], u0[n:2*n], u0[2*n:], s.b.copy(), old, dt, True); J = J.toarray()
    D = np.zeros_like(J)
    for k in range(3 * n):
        e = 1e-6 * max(abs(u0[k]) if k >= 2 * n else 1.0, 1e-3); up, um = u0.copy(), u0.copy(); up[k] += e; um[k] -= e
        D[:, k] = (F(up) - F(um)) / (2 * e)
    print("\n%-8s w=%.2f  faces %-7s a_u=%.2f  flow alone converged %s; drops 94..99: %s" % (form, wb, rule, au, ok, " ".join("%.4f" % dr[j] for j in range(94, 100))))
    for a, rn_ in enumerate(("whole", "floodplain", "energy")):
        print("   %-10s " % rn_ + "  ".join("%.1e" % (np.max(np.abs(J[a*n:(a+1)*n, bcol*n:(bcol+1)*n] - D[a*n:(a+1)*n, bcol*n:(bcol+1)*n])) / max(np.max(np.abs(J[a*n:(a+1)*n, bcol*n:(bcol+1)*n])), 1e-300)) for bcol in range(3)))
