"""
The face below the outlet node with base level as the cell below
(`_base_level_section`; rule "law", fitted weight, `_outlet_fit`, a water
level given at base level), in the evolving-channel solver itself.

1. Jacobian of the coupled system against central differences of its
   residuals (largest difference relative to the largest entry), for the sand
   river of tests/test_dynamic_against_base.py with a water level 3 m above
   the valley floor at base level, at the flow of the initial bed: width
   held, and width on its own law; and the same with the Jacobian taken from
   a solver whose outlet face is the node's own, to show that the check sees
   the face.
2. Refinement: the sand backwater at fixed width of
   analysis-fixed-channel/sand_outlet_refinement.py (500 yr in 5-yr steps,
   cells of 4, 2, 1 and 0.5 km), with `_friction_fit = 10/3` and
   with `_outlet_fit` off ("no outlet": the reach to base level takes the
   outlet node's own friction slope, and the face below it the node's own
   section), and with `_outlet_fit = True` and the face below the outlet node
   as the node's own section ("own": `_base_level_section` made to return
   None) or with base level as the cell below ("base level"). Printed: the rise of the valley's
   mean bed at x = 0, 100 and 196 km [m], and for the rise at 0 km the
   difference from the 0.5-km run and the ratio of successive differences
   (2: first order in the cell; 4: second order).
Run: PYTHONPATH=src:tests python docs/analysis-outlet-cell/outlet_face_check.py
"""
import sys, warnings
import numpy as np
from test_dynamic_against_base import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

warnings.simplefilter("ignore")
print(__doc__)
r = RIVERS["sand"]; L = x_bl(r)


def network(X, Qs, b=None):
    nw = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (L - X)], Q=[np.full(X.size, r["Q"])],
                       B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=L, z_bl=0.0, Q_s_0=Qs,
                       water_surface_bl=3.0)
    if b is not None:
        nw.set_segment_field(0, "b_engineered", b)
    return nw


k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(r["X"], 1e-6), r["c"], Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b)
Qs, b0 = float((sec["Qc"] + sec["Qf"])[0]), float(first.b[0])
print("reach %.0f km; supply %.6g m3/s; width %.4f m; water level at base level 3 m" % (L / 1e3, Qs, b0))

def jacobian_miss(s, J_from=None):
    """Largest difference between the Jacobian of the coupled system and
    central differences of its residuals, relative to the largest entry, at
    the solver's state moved by 1e-4 m in the beds and 1e-4 of the depth
    (random, seed 0). ``J_from``: another solver to take the Jacobian from."""
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR

    def residual(x):
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, False)[0]

    q = J_from or s
    J = q._system(zt, zf, h, q._width(h, zf - zt, b, b, dt), zt, zf, b, dt, True)[2].toarray()
    x = np.concatenate([zt, zf, h])
    miss = out = 0.0
    rows = [s._out, n + s._out]                # the outlet cell's two sediment balances
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        D = np.abs((residual(xp) - residual(xm)) / (2.0 * dx) - J[:, k])
        miss, out = max(miss, D.max()), max(out, D[rows].max())
    return miss / np.max(np.abs(J)), out / np.max(np.abs(J))


print("\n1. Jacobian miss relative to the largest entry: over all rows; in the outlet cell's two sediment")
print("   rows; and in those two rows with the Jacobian taken from a solver whose face below the outlet")
print("   node is the node's own (the check sees the face)")
X = r["X"]
for label, make in (("width held", lambda: EvolvingChannelSolver(network(X, Qs, np.full(X.size, b0)), r["c"], Xi=0.1, width="fixed", friction_fit=10 / 3)),
                    ("width on its law", lambda: EvolvingChannelSolver(network(X, Qs), r["c"], Xi=0.1, k_w=k_w, friction_fit=10 / 3))):
    s = make(); s._outlet_fit = True
    s.h = s._flow_only(tol=1e-9, max_iter=200)[0]
    assert s._base_level_section(s.z_f - s.z_t, s.b) is not None
    other = make(); other._outlet_fit = True
    other._base_level_section = lambda H, b: None
    print("  %-17s %.2e   %.2e   %.2e" % ((label,) + jacobian_miss(s) + (jacobian_miss(s, other)[1],)), flush=True)

print("\n2. Refinement of the rise of the bed after 500 yr")
for label, face in (("no outlet", None), ("own", False), ("base level", True)):
    rows = []
    for dx in (4000.0, 2000.0, 1000.0, 500.0):
        X = np.arange(0.0, L - 0.5 * dx, dx)
        s = EvolvingChannelSolver(network(X, Qs, np.full(X.size, b0)), r["c"], Xi=0.1, width="fixed",
                                  friction_fit=10 / 3)
        s._outlet_fit = face is not None
        if not face:
            s._base_level_section = lambda H, b: None
        m0 = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
        k = [int(np.searchsorted(X, v)) for v in (0.0, 100e3, 196e3)]
        s.evolve(100, 5 * YR)
        m = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn - m0
        rows.append((dx, m[k[0]], m[k[1]], m[k[2]]))
        print("  %-10s dx %5g: rise at 0, 100, 196 km: %.4f %.4f %.4f" % (label, dx, m[k[0]], m[k[1]], m[k[2]]), flush=True)
    d = [abs(row[1] - rows[-1][1]) for row in rows[:-1]]
    print("  %-10s rise at 0 km less that on 0.5 km: %s; ratios %s"
          % (label, " ".join("%.4f" % v for v in d), " ".join("%.2f" % (d[j] / d[j + 1]) for j in range(len(d) - 1))))
