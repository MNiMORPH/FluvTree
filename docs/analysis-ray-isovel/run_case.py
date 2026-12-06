"""
One case of AW's ray-isovel experiment (Kean and Smith's method as coded in
~/models/ray-isovel at d52140e; ray_isovel_copy.py is ray-isovel.py with the
half-width and the cells per meter read from the environment and plt.show
removed, nothing else changed): a rectangular section 1 m deep, slope 0.01.
Printed, for the nodes on the flat bed: the boundary shear stress [Pa] at
the center and its lateral profile, MPM bed load q_s(y) with D set so that
the center stands at 1.2 of the critical Shields number (0.0495), and how
localized the load is: the effective width (integral q)^2 / integral q^2 over
the bed width, and the share of the bed width that carries 90 % of the load.
Run (conda env fenicsx-env): HALF_WIDTH=4 MPLBACKEND=Agg python run_case.py
"""
import os, sys, runpy
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.environ.get("OUT", here))
ns = runpy.run_path(os.path.join(here, "ray_isovel_copy.py"))
y, z, tau = ns["y_perim_values"], ns["z_perim_values"], ns["boundary_shear_stress"]
rho, g = ns["rho"], ns["g"]
bed = z == 0
yb, tb = y[bed], tau[bed]
o = np.argsort(yb); yb, tb = yb[o], tb[o]
tc = np.interp(0.0, yb, tb)
D = tc / (1.2 * 0.0495 * 1650 * g)                 # center at 1.2 of critical
ts = tb / (1650 * g * D)
q = 3.97 * np.maximum(ts - 0.0495, 0.0) ** 1.5 * (1.65 * g) ** 0.5 * D ** 1.5
W = yb[-1] - yb[0]
tr = lambda f: float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(yb)))
Qs = tr(q)
weff = Qs ** 2 / tr(q * q) if Qs > 0 else 0.0
# least width holding 90 % of the load: cells sorted by q
dy = np.gradient(yb); k = np.argsort(-q); c = np.cumsum((q * dy)[k]) / np.sum(q * dy)
w90 = float(np.sum(dy[k][: int(np.searchsorted(c, 0.9)) + 1]))
print("half-width %g m, depth 1 m, slope %g; bed nodes %d; bed width %.2f m" % (yb[-1], ns["S"], yb.size, W))
print("stress at the center %.2f Pa (rho g h S = %.2f); D for 1.2 of critical there %.4f m" % (tc, rho * g * 1.0 * ns["S"], D))
print("stress over that at the center, at |y|/half-width 0, .25, .5, .75, .9, .95: %s" % " ".join(
    "%.3f" % (np.interp(f * yb[-1], yb, tb) / tc) for f in (0, .25, .5, .75, .9, .95)))
print("width of bed where the bed moves (Shields > critical): %.2f m (%.3f of the bed)" % (tr((ts > 0.0495) * 1.0), tr((ts > 0.0495) * 1.0) / W))
print("effective width of the load %.2f m (%.3f of the bed); least width holding 90 %% of it %.2f m (%.3f)" % (weff, weff / W, w90, w90 / W))
np.savez(os.path.join(here, "case_hw%g.npz" % yb[-1]), y=yb, tau=tb, q=q, D=D)
