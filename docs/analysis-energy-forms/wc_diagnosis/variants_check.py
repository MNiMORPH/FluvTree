"""Instrument check for variants.py: (1) with the solver's own choices the
re-implementation returns the same faces and the same Jacobian as the solver
(identity, at a failing state of the fill case); (2) each variant's Jacobian
against central differences at an uneven smooth state of the fill case.
Run: timeout 300 python variants_check.py"""
import numpy as np
from common import make, restore, YR
from variants import install, VARIANTS
st = np.load("state_wc_law_k0_y2_s12.npz")
a = make(); dt = restore(a, st); b = make(); restore(b, st); install(b, *VARIANTS["base"])
old = lambda s: (s.z_t, s.z_f, s.b)
ra, _, Ja = a._reduced(a.z_t.copy(), a.z_f.copy(), a.h.copy(), a.b.copy(), old(a), dt, True)
rb, _, Jb = b._reduced(b.z_t.copy(), b.z_f.copy(), b.h.copy(), b.b.copy(), old(b), dt, True)
print("(1) identity with the solver at state_wc_law_k0_y2_s12.npz: max|res difference| %.3e (max|res| %.3e); max|J difference| %.3e (max|J| %.3e)" % (
    np.max(np.abs(ra - rb)), np.max(np.abs(ra)), np.max(np.abs((Ja - Jb).toarray())), np.max(np.abs(Ja.toarray()))))
print("(2) Jacobian against central differences (eps 1e-6 m) at the starting state moved by smooth waves (z_t 0.05 sin 0.7k, z_f 0.03 cos 0.4k, h x (1 + 0.02 sin(1.3k + 1))), dt 0.25 yr: variant | max|J - D| / max|J|")
for name, modes in VARIANTS.items():
    s = make(); n = s._n; k = np.arange(n)
    s.z_t = s.z_t + 0.05 * np.sin(0.7 * k); s.z_f = s.z_f + 0.03 * np.cos(0.4 * k); s.h = s.h * (1 + 0.02 * np.sin(1.3 * k + 1.0))
    s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); install(s, *modes)
    o = (s.z_t.copy(), s.z_f.copy(), s.b.copy()); x0 = np.concatenate([s.z_t, s.z_f, s.h]); d = 0.25 * YR
    R = lambda x, jac=False: s._reduced(x[:n], x[n:2*n], x[2*n:], s.b.copy(), o, d, jac)
    res, _, J = R(x0, True); J = J.toarray(); D = np.zeros_like(J)
    for col in range(3 * n):
        e = np.zeros(3 * n); e[col] = 1e-6
        D[:, col] = (R(x0 + e)[0] - R(x0 - e)[0]) / 2e-6
    print("  %-26s | %.2e" % (name, np.max(np.abs(J - D)) / np.max(np.abs(J))), flush=True)
print("(3) the knob bites: at the same uneven state, variant | max|res - res(base)| [m] | max|J - J(base)| | max|J - D| over the entries where J differs from J(base) by more than 1e-9, relative to max|J| there")
base = None
for name, modes in VARIANTS.items():
    s = make(); n = s._n; k = np.arange(n)
    s.z_t = s.z_t + 0.05 * np.sin(0.7 * k); s.z_f = s.z_f + 0.03 * np.cos(0.4 * k); s.h = s.h * (1 + 0.02 * np.sin(1.3 * k + 1.0))
    s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); install(s, *modes)
    o = (s.z_t.copy(), s.z_f.copy(), s.b.copy()); x0 = np.concatenate([s.z_t, s.z_f, s.h]); d = 0.25 * YR
    R = lambda x, jac=False: s._reduced(x[:n], x[n:2*n], x[2*n:], s.b.copy(), o, d, jac)
    res, _, J = R(x0, True); J = J.toarray()
    if base is None: base = (res, J); continue
    m = np.abs(J - base[1]) > 1e-9; cols = np.flatnonzero(m.any(axis=0)); D = np.zeros_like(J)
    for col in cols:
        e = np.zeros(3 * n); e[col] = 1e-6
        D[:, col] = (R(x0 + e)[0] - R(x0 - e)[0]) / 2e-6
    print("  %-26s | %.3e | %.3e | %.2e (%d entries)" % (name, np.max(np.abs(res - base[0])), np.max(np.abs(J - base[1])), np.max(np.abs(J - D)[m]) / np.max(np.abs(J[m])), int(m.sum())), flush=True)
