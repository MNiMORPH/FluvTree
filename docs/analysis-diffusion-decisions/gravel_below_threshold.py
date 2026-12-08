"""Item 4: gravel in width_mode="valley" where the flow over the valley is below the threshold of motion: one 50-yr step under Picard and under the default (auto). Run from docs/analysis-diffusion-decisions."""
import sys, warnings
sys.path.insert(0, "../../src")
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.gravel import GravelClosure
G = GravelClosure(D=0.03); Q, S = 100.0, 2e-3
X = np.arange(0.0, 20e3 + 1, 500.0); XBL = X[-1] + 500.0
b_thr = G.channel_width(Q, S); QS0 = G.sediment_discharge(Q, S); DT = 50 * 3.15576e7
B = np.linspace(3.0, 0.3, X.size) * b_thr
rn = build_network([[]], [[]], x=[X.copy()], z=[1.5 * S * (XBL - X)], Q=[np.full(X.size, Q)], B=[B.copy()], x_bl=XBL, z_bl=0.0, Q_s_0=QS0)
sv = DiffusionSolver(rn, G, width_mode="valley")
z = np.concatenate(sv._pull_z()); Sf, Bv = sv._face_slope_width(z)
F = sv._face_flux_law(sv._fQ, Sf, Bv)
print("initial faces with zero flux (below threshold):", int(np.sum((F == 0) & (sv._fu >= 0))), "of", int(np.sum(sv._fu >= 0)))
print("tau*/tau*c on first faces:", np.round(G.shields_stress_fixed_width(sv._fQ[:5], Sf[:5], Bv[:5]) / G.tau_star_c, 3))
for it, tol in (("picard", 1e-10), ("picard", 1e-6), ("auto", 1e-6)):
    rn2 = build_network([[]], [[]], x=[X.copy()], z=[1.5 * S * (XBL - X)], Q=[np.full(X.size, Q)], B=[B.copy()], x_bl=XBL, z_bl=0.0, Q_s_0=QS0)
    sv2 = DiffusionSolver(rn2, G, width_mode="valley")
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        sv2.evolve(nt=1, dt=DT, tol=tol, max_iter=500, iteration=it)
    z2 = rn2.get_segment_field(0, "z")
    print(it, tol, "finite", np.all(np.isfinite(z2)), [str(w.message)[:110] for w in wl])
