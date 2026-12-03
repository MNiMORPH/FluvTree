"""FluvTree (EvolvingChannelSolver energy rows, as ../analysis-mascaret-check/ours.py, 500-m cells,
divided channel) for the overbank backwater case with the velocity-head coefficient replaced,
by monkeypatching EvolvingChannelSolver._section in this process only (no source edited):
  alpha : unchanged (Coriolis alpha from the conveyances; FluvTree as is)
  one   : coefficient 1
  beta  : the Boussinesq beta = (K_c^2/A_c + K_f^2/A_f) A / K^2 in place of alpha (still energy form)
  zero  : no velocity head
Writes fluvtree_coef.json: x (cell centers), water level for each.
Columns printed: coef, level at x = 181.5 km [m], and the D-Flow FM baseline (100-m nodes,
interpolated linearly to the cell centers) minus FluvTree: max |d| [m] over x <= 200 km, where [km],
d at 181.5 km [m], median |d| [m].
"""
import sys, os, json, copy, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-stage2-benchmark"))
from rivers import RIVERS, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS
warnings.simplefilter("ignore")
orig = ECS._section
MODE = {"c": "alpha"}
def patched(self, h, H, b, Q=None, B=None, rouse=True, only_width=False):
    d = orig(self, h, H, b, Q=Q, B=B, rouse=rouse, only_width=only_width)
    if only_width or MODE["c"] == "alpha":
        return d
    Qv = self._Qn if Q is None else Q; Bv = self._Bn if B is None else B
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = self._flow(h, np.maximum(H, 0.0), b, Qv, Bv)
    K, A = K_c + K_f, A_c + A_f; u = Qv / A; wet = y > 0
    c = {"one": 1.0, "zero": 0.0}.get(MODE["c"])
    if MODE["c"] == "beta":
        c = (K_c**2 / A_c + np.where(wet, K_f**2 / np.where(wet, A_f, 1.0), 0.0)) * A / K**2
    d["E"] = h + c * u * u / (2.0 * self.g)
    return d
ECS._section = patched
print(__doc__)
D = json.load(open(os.path.join(HERE, "..", "analysis-delft-benchmark", "delft_backwater_overbank.json")))
out = {}
for mode in ("alpha", "one", "beta", "zero"):
    MODE["c"] = mode; m = 4
    r = dict(RIVERS["sand"]); c = copy.copy(r["c"]); c.hydraulic_radius = True; r["c"] = c
    dx0 = r["X"][1] - r["X"][0]; xbl = r["X"][-1] + dx0
    r["X"] = np.arange(0, xbl - 0.5 * dx0 / m, dx0 / m)
    s0 = ECS(net(r, 1.0), c, Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
    o = s0._out; Hh = s0.z_f - s0.z_t
    level = s0.z_bl - Hh[o] + s0.h[o] + 3.0
    s = ECS(net(r, 1.0), c, Xi=1.0, k_w=s0.k_w, water_level=level)
    n = s._n; zt, zf, b = s.z_t.copy(), s.z_f.copy(), s.b.copy(); h = s.h.copy()
    def Gf(h):
        r = s._system(zt, zf, h, b, zt, zf, b, 1.0, False)[0]
        return None if r is None else r[2 * n:]
    for it in range(80):
        g = Gf(h)
        if np.abs(g).max() < 1e-10: break
        J = np.zeros((n, n))
        for k in range(n):
            e = 1e-7 * h[k]; h1 = h.copy(); h1[k] += e; J[:, k] = (Gf(h1) - g) / e
        step = np.linalg.solve(J, -g); damp = 1.0
        while True:
            h2 = h + damp * step
            g2 = Gf(h2) if np.all(h2 > 0) else None
            if g2 is not None and np.abs(g2).max() < np.abs(g).max(): break
            damp *= 0.5
        h = h2
    x = np.asarray(s.x).ravel(); w = zt + h
    out[mode] = dict(x=x.tolist(), water=w.tolist(), residual=float(np.abs(g).max()), level_bl=float(level))
    d = np.interp(x, D["x"], D["water"]) - w; mk = x <= 200000.0; i = np.argmax(np.abs(d[mk]))
    print(f"{mode:>6}: residual {np.abs(g).max():.1e} m, level_bl {level:.6f} m; level(181.5 km) "
          f"{np.interp(181500., x, w):.6f} m; D - FT: max|d| {np.abs(d[mk]).max():.4f} m at {x[mk][i]/1000:.1f} km, "
          f"d(181.5) {np.interp(181500., x, d):.4f} m, median|d| {np.median(np.abs(d[mk])):.4f} m", flush=True)
json.dump(out, open(os.path.join(HERE, "fluvtree_coef.json"), "w"))
