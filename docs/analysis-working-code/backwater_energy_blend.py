"""As backwater_energy_forms.py (flow alone on the bed and widths at the start of
the stuck step, state 13), with a third form that holds both rules in one row:
  both(w)  centered row + w * (step row of the reach below - step row of the
           reach above), for nodes with a node above and a node below:
           [E[i-1] - E[i+1] - 2 L S[i]]
           + w * [(E[i] - E[i+1]) - (E[i-1] - E[i]) - L (S[i+1] - S[i-1]) / 2]
           The first bracket: the SUM of the cell's two face drops is set by its
           own friction slope (the centered rule). The second: the DIFFERENCE of
           its two face drops is the change of friction slope across it (what the
           standard step adds). Head and outlet rows as in the solver.
           (Written for even cells and one node above; this reach has both.)
Printed per form: the drops of the energy line below nodes 90 to 99 [m]; least
drop; largest difference of depth from the standard step's [m].
Run: PYTHONPATH=../../src python backwater_energy_blend.py"""
import sys, io, contextlib
import numpy as np
from scipy import sparse
with contextlib.redirect_stdout(io.StringIO()):
    import backwater_energy_forms as f
s, st, n = f.s, f.st, f.n
print(__doc__)
def both(w):
    def rows(zt, zf, h, b):
        G, J = s._energy_rows(zt, zf, h, b, True); J = J.tolil()
        H = zf - zt; q = s._section(h, H, b); dh = 1e-7 * h; q1 = s._section(h + dh, H, b)
        dE, dS = (q1["E"] - q["E"]) / dh, (q1["S"] - q["S"]) / dh; lev = zt + q["E"]; L = s._Ldown
        for i in range(1, n - 1):
            G[i] += w * (2 * lev[i] - lev[i - 1] - lev[i + 1] - 0.5 * L[i] * (q["S"][i + 1] - q["S"][i - 1]))
            J[i, i] += w * 2 * dE[i]
            J[i, i - 1] += w * (-dE[i - 1] + 0.5 * L[i] * dS[i - 1])
            J[i, i + 1] += w * (-dE[i + 1] - 0.5 * L[i] * dS[i + 1])
        return G, J.tocsc()
    return rows
for which in (11, 13):
    zt, zf, h0, b = (st["%s_%d" % (nm, which)].copy() for nm in ("z_t", "z_f", "h", "b"))
    print("\n=== state %d ===\n%-14s" % (which, "drop below node") + "  ".join("%7d" % j for j in range(90, 100)) + "   least drop   depth - step's")
    hs = f.solve(f.step_rows, zt, zf, h0, b)[0]
    for name, rows in (("centered", f.centered), ("both(0.1)", both(0.1)), ("both(0.25)", both(0.25)), ("both(0.5)", both(0.5)), ("both(1)", both(1.0)), ("step", f.step_rows)):
        h, ok, it = f.solve(rows, zt, zf, h0, b); q = s._section(h, zf - zt, b); lev = zt + q["E"]; d = lev[:-1] - lev[1:]
        print("%-14s " % name + "  ".join("%7.4f" % d[j] for j in range(90, 100)) + "   %.5f      %.4f %s" % (d.min(), np.max(np.abs(h - hs)), "" if ok else "(NOT converged)"))
