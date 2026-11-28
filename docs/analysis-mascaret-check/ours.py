"""FluvTree's side of the check against MASCARET: steady flow over a FIXED bed.

Sand river of the tests (D 0.5 mm, n 0.035, Q 12,000 m3/s, valley 20 km, slope
1.5e-4), closure with the hydraulic radius, channel and bed as the solver starts
them (uniform, bankfull at normal flow).  The water level at base level is set
`offset` above the normal water level there.  The bed, the floodplain and the
channel width are held; the flow depths of all cells are solved from the solver's
own flow equations (the energy rows of EvolvingChannelSolver._system; Newton with a
Jacobian by differences).  Cells of 2 km / m.  Writes case_<name>_m<m>.json: the
geometry for MASCARET and this solver's water levels.
Run: PYTHONPATH=../../src python ours.py [debord]
With `debord`, the sections carry the Debord formula (floodplain_interaction="debord")
and the files are case_<name>_m<m>_debord.json."""
import sys, json, copy, subprocess, warnings
import numpy as np
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

DEBORD = "debord" in sys.argv[1:]
KW = dict(floodplain_interaction="debord") if DEBORD else {}
TAG = "_debord" if DEBORD else ""
print(__doc__)
print("floodplain_interaction:", KW.get("floodplain_interaction"))
print("solver: git", subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip())
warnings.simplefilter("ignore")
for name, offset in (("drawdown", -1.5), ("normal_flow", 0.0), ("backwater_overbank", 3.0)):
    for m in (1, 2, 4):
        r = dict(RIVERS["sand"]); c = copy.copy(r["c"]); c.hydraulic_radius = True; r["c"] = c
        dx0 = r["X"][1] - r["X"][0]; xbl = r["X"][-1] + dx0
        r["X"] = np.arange(0, xbl - 0.5 * dx0 / m, dx0 / m)
        s0 = EvolvingChannelSolver(net(r, 1.0), c, Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6), **KW)
        o = s0._out; H = s0.z_f - s0.z_t
        level = s0.z_bl - H[o] + s0.h[o] + offset           # normal water level at base level, plus offset
        if name == "normal_flow":                     # normal flow: the check of the two resistance laws
            s = s0
        else:
            s = EvolvingChannelSolver(net(r, 1.0), c, Xi=1.0, k_w=s0.k_w, water_level=level, **KW)
        n = s._n; zt, zf, b = s.z_t.copy(), s.z_f.copy(), s.b.copy(); h = s.h.copy()
        G = lambda h: s._system(zt, zf, h, b, zt, zf, b, 1.0, False)[0]
        for it in range(60):
            g = G(h)
            if g is None: raise RuntimeError("energy line rises downstream at a trial state")
            g = g[2 * n:]
            if np.abs(g).max() < 1e-10: break
            J = np.zeros((n, n))
            for k in range(n):
                e = 1e-7 * h[k]; h1 = h.copy(); h1[k] += e
                J[:, k] = (G(h1)[2 * n:] - g) / e
            step = np.linalg.solve(J, -g); damp = 1.0
            while True:
                h2 = h + damp * step
                g2 = G(h2) if np.all(h2 > 0) else None
                if g2 is not None and np.abs(g2[2 * n:]).max() < np.abs(g).max(): break
                damp *= 0.5
                if damp < 1e-6: raise RuntimeError("no descent")
            h = h2
        sec = s._section(h, zf - zt, b)
        x = np.concatenate(s.x) if isinstance(s.x, (list, tuple)) else np.asarray(s.x)
        out = dict(name=name, m=m, x=x.tolist(), x_bl=float(xbl), z_t=zt.tolist(), z_f=zf.tolist(),
                   z_bl_floodplain=float(s.z_bl), b=float(b[0]), B=float(s._Bn[0]), Q=float(s._Qn[0]),
                   manning_n=float(1.0 / s._K), level_bl=float(level), bank=float(H[0]),
                   water=(zt + h).tolist(), h=h.tolist(), phi=sec["phi"].tolist(), iterations=it,
                   residual=float(np.abs(g).max()))
        json.dump(out, open(f"case_{name}_m{m}{TAG}.json", "w"))
        print(f"{name:>20} cells {dx0 / m:6g} m: {it} iterations, residual {np.abs(g).max():.1e} m; "
              f"depth at head {h[0]:.4f} m, at outlet {h[o]:.4f} m; bank {H[0]:.4f} m; "
              f"floodplain's share of the water at outlet {sec['phi'][o]:.4f}")
