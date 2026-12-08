"""The flow alone, on the bed and widths at the start of the stuck step of the
sand backwater (3.25 yr; backwater_return_states.npz, state 13; and state 11, the
start of the step that works), solved with two forms of the energy equation:
  centered  the solver's: (E[above] - E[below]) = S[i] * (L_above + L_below)
            (EvolvingChannelSolver._energy_rows)
  step      the standard step: E[i] - E[below] = L * (S[i] + S[below]) / 2;
            at the outlet E[o] - (level at base level) = S[o] * L[o]
E: thalweg + specific energy [m]; S: friction slope of the node's own section.
Printed: the drops of the energy line from node to node [m] over nodes 90 to
100, the depths [m], and over the whole reach the largest alternation, defined
as |drop[k] - (drop[k-1] + drop[k+1]) / 2| over the mean of the three.
Run: PYTHONPATH=../../src python backwater_energy_forms.py"""
import sys, warnings
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
r = RIVERS["sand"]; c = r["c"]; X = r["X"]; st = np.load("backwater_return_states.npz")
rn = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                   B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=float(st["Qs"]))
s = EvolvingChannelSolver(rn, c, Xi=0.1, k_w=k_w_for_widening_time(r, 0.07), water_level=3.0)
print(__doc__); n = s._n

def step_rows(zt, zf, h, b):
    H = zf - zt; q = s._section(h, H, b); dh = 1e-7 * h; q1 = s._section(h + dh, H, b)
    dE, dS = (q1["E"] - q["E"]) / dh, (q1["S"] - q["S"]) / dh
    i, dn, L = s._inn, s._down[s._inn], s._Ldown; o = s._out
    kind, bc_a, _ = s._boundary(zt, H, b); assert kind == "level"
    lev = zt + q["E"]; G = np.zeros(n)
    G[i] = lev[i] - lev[dn] - 0.5 * L[i] * (q["S"][i] + q["S"][dn])
    G[o] = lev[o] - bc_a - q["S"][o] * L[o]
    J = sparse.lil_matrix((n, n))
    J[i, i] = dE[i] - 0.5 * L[i] * dS[i]; J[i, dn] = -dE[dn] - 0.5 * L[i] * dS[dn]
    J[o, o] = dE[o] - dS[o] * L[o]
    return G, J.tocsc()

def solve(rows, zt, zf, h, b):
    h = h.copy(); G, J = rows(zt, zf, h, b); norm = np.max(np.abs(G))
    for it in range(60):
        if norm < 1e-10: return h, True, it
        d = spsolve(J, -G); a = 1.0
        for _ in range(40):
            h2 = h + a * d
            if np.all(h2 > 0):
                G2, J2 = rows(zt, zf, h2, b)
                if np.max(np.abs(G2)) < norm: break
            a *= 0.5
        else: return h, False, it
        h, G, J, norm = h2, G2, J2, np.max(np.abs(G2))
    return h, norm < 1e-10, it

def centered(zt, zf, h, b):
    G, J = s._energy_rows(zt, zf, h, b, True); return G, J.tocsc()

for which, name in ((11, "start of the step that works"), (13, "start of the stuck step")):
    zt, zf, h0, b = (st["%s_%d" % (nm, which)].copy() for nm in ("z_t", "z_f", "h", "b"))
    print("\n=== state %d: %s ===" % (which, name))
    out = {}
    for form, rows in (("centered", centered), ("step", step_rows)):
        h, ok, it = solve(rows, zt, zf, h0, b); q = s._section(h, zf - zt, b); lev = zt + q["E"]
        d = lev[:-1] - lev[1:]; alt = np.abs(d[1:-1] - 0.5 * (d[:-2] + d[2:])) / ((d[:-2] + d[1:-1] + d[2:]) / 3)
        k = int(np.argmax(alt)); out[form] = (h, d)
        print("%-8s converged %s in %d iterations; largest change of depth from the saved state %.2e m; least drop %.5f m (below node %d); largest alternation %.3f (drop below node %d); median alternation %.4f"
              % (form, ok, it, np.max(np.abs(h - h0)), d.min(), int(np.argmin(d)), alt[k], k + 1, np.median(alt)))
    print("drop below node   " + "  ".join("%7d" % j for j in range(90, 100)))
    for form in ("centered", "step"):
        print("%-8s [m]      " % form + "  ".join("%7.4f" % out[form][1][j] for j in range(90, 100)))
    print("depth at node     " + "  ".join("%7d" % j for j in range(90, 101)))
    for form in ("centered", "step"):
        print("%-8s [m]      " % form + "  ".join("%7.3f" % out[form][0][j] for j in range(90, 101)))
    print("largest difference of depth between the two forms: %.4f m at node %d" % (np.max(np.abs(out["centered"][0] - out["step"][0])), int(np.argmax(np.abs(out["centered"][0] - out["step"][0])))))
    print("bed drop below node" + "  ".join("%7.4f" % (zt[j] - zt[j + 1]) for j in range(90, 100)))
    print("width at node     " + "  ".join("%7.0f" % b[j] for j in range(90, 101)))
    print("bank at node      " + "  ".join("%7.3f" % (zf - zt)[j] for j in range(90, 101)))
