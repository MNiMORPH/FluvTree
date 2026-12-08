"""Independent integration of steady gradually varied flow for the overbank backwater
case, written for this diagnosis (it uses no FluvTree or D-Flow FM code).

Geometry and flow from ../analysis-delft-benchmark/case_backwater_overbank_m1.json
(the same numbers both models were given): rectangular channel width b, bank height H,
flat floodplain to valley width B with vertical walls, Manning n in both parts,
discharge Q, thalweg linear from x = 0 to the base level at x_bl, water level level_bl
imposed at x_bl.  g = 9.805 m/s2 (FluvTree's g and D-Flow FM's Ag in these cases).

Section (divided channel, the interface not wetted):
  channel     A_c = b h,  P_c = b + 2 min(h, H),  K_c = A_c R_c^(2/3) / n
  floodplain  y = h - H.  eps = 0: A_f = W y, P_f = W + 2 y  (W = B - b; FluvTree's `_flow`)
              eps > 0: D-Flow FM's table (levels 0, H, H + eps; widths b, b, B), per
              GetTabulatedSizes: for 0 < y < eps the floodplain is a trapezoid widening from
              0 to W, A_f = w y / 2 with w = W y / eps, P_f = 2 sqrt(w^2 / 4 + y^2); above,
              A_f = W (y - eps / 2), P_f = 2 sqrt(W^2 / 4 + eps^2) + 2 (y - eps);
              a floodplain counts only with P_f > 1e-3 m (cross_helper.f90 getConveyance).
  K = K_c + K_f;  S_f = (Q / K)^2
  alpha (Coriolis, energy)    = (K_c^3 / A_c^2 + K_f^3 / A_f^2) / (K^3 / A^2)
  beta  (Boussinesq, momentum) = (K_c^2 / A_c + K_f^2 / A_f) A / K^2

Two continuous formulations, each integrated upstream from x_bl in a conserved variable
(no derivative of the section is taken, so the kink at the bank top is handled exactly):
  energy   (coefficient c):  d/dx [z_t + h + c Q^2 / (2 g A^2)] = -S_f
  momentum (coefficient c):  d/dx [c Q^2 / (g A) + I1(h)] = A (S0 - S_f),  I1 = int_0^h A dh'
                             (prismatic section; equivalent to
                             (1/(g A)) d(c Q^2 / A)/dx + d(zeta)/dx + S_f = 0)
  c = 1 gives the same equation in both forms (a check of the integrator).
Inversion of the conserved variable for h on the subcritical branch by brentq;
integration by scipy solve_ivp (DOP853, rtol 1e-12, atol 1e-12, max_step 25 m).

Also a DISCRETE emulation of D-Flow FM's steady equations WITHOUT advection
(AdvecType = 0): nodes every dx; on the link from node i to node i + 1,
  g (zeta_{i+1} - zeta_i) / dx + g Q^2 / K(hu)^2 = 0,  hu = zeta_i - z_t,i
(water depth at the link from the upwind node, `sethu.f90` with limtyphu 0, and the bed at
the link = the upstream node's, `getblu_from_bob.f90`), started at the last node from a
given level.

Run: python independent_gvf.py      (prints a summary and writes gvf_profiles.json)
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
G = json.load(open(os.path.join(HERE, "..", "analysis-delft-benchmark", "case_backwater_overbank_m1.json")))
g = 9.805
b, B, H, Q, n = G["b"], G["B"], G["bank"], G["Q"], G["manning_n"]
W = B - b
x_bl, level_bl = G["x_bl"], G["level_bl"]
zt0 = G["z_t"][0]
zt_bl = G["z_bl_floodplain"] - H
S0 = (zt0 - zt_bl) / x_bl
zt = lambda x: zt_bl + S0 * (x_bl - x)


def section(h, eps=0.0):
    """dict of A_c, A_f, P_c, P_f, K_c, K_f, K, A, alpha, beta, I1 at depth h (scalar)."""
    A_c = b * h
    P_c = b + 2.0 * min(h, H)
    y = max(h - H, 0.0)
    if eps == 0.0:
        A_f, P_f = W * y, (W + 2.0 * y if y > 0 else 0.0)
        I1_f = 0.5 * W * y * y
    elif y < eps:
        w = W * y / eps
        A_f, P_f = 0.5 * w * y, 2.0 * np.sqrt(0.25 * w * w + y * y)
        I1_f = W * y ** 3 / (6.0 * eps)
    else:
        A_f = W * (y - 0.5 * eps)
        P_f = 2.0 * np.sqrt(0.25 * W * W + eps * eps) + 2.0 * (y - eps)
        I1_f = W * (eps ** 2 / 6.0 + 0.5 * (y * y - eps * eps) - 0.5 * eps * (y - eps))
    K_c = A_c * (A_c / P_c) ** (2 / 3.0) / n
    fp = A_f > 0 and P_f > (1e-3 if eps > 0 else 0.0)
    K_f = A_f * (A_f / P_f) ** (2 / 3.0) / n if fp else 0.0
    K, A = K_c + K_f, A_c + A_f
    alpha = (K_c ** 3 / A_c ** 2 + (K_f ** 3 / A_f ** 2 if fp else 0.0)) / (K ** 3 / A ** 2)
    beta = (K_c ** 2 / A_c + (K_f ** 2 / A_f if fp else 0.0)) * A / K ** 2
    return dict(A_c=A_c, A_f=A_f, P_c=P_c, P_f=P_f, K_c=K_c, K_f=K_f, K=K, A=A, alpha=alpha,
                beta=beta, I1=0.5 * b * h * h + I1_f)


def coef(sec, which):
    return {"alpha": sec["alpha"], "beta": sec["beta"], "one": 1.0, "zero": 0.0}[which]


def integrate(form, which, eps=0.0, x_out=None, h_start=None):
    """Water level at x_out [m] (default every 25 m) by the continuous formulation `form`
    ('energy' or 'momentum') with coefficient `which` ('alpha', 'beta', 'one', 'zero')."""
    def Y(h, x):
        s = section(h, eps)
        c = coef(s, which)
        if form == "energy":
            return zt(x) + h + c * Q * Q / (2 * g * s["A"] ** 2)
        return c * Q * Q / (g * s["A"]) + s["I1"]

    def h_of(Yv, x):
        return brentq(lambda h: Y(h, x) - Yv, 2.0, 60.0, xtol=1e-14, rtol=1e-15, maxiter=500)

    def rhs(x, yv):
        h = h_of(yv[0], x)
        s = section(h, eps)
        Sf = (Q / s["K"]) ** 2
        return [-Sf] if form == "energy" else [s["A"] * (S0 - Sf)]

    h_b = (level_bl - zt(x_bl)) if h_start is None else h_start
    x_out = np.arange(x_bl, -1e-9, -25.0) if x_out is None else np.sort(np.asarray(x_out))[::-1]
    sol = solve_ivp(rhs, (x_bl, float(x_out[-1])), [Y(h_b, x_bl)], method="DOP853", t_eval=x_out,
                    rtol=1e-12, atol=1e-12, max_step=25.0)
    h = np.array([h_of(v, x) for v, x in zip(sol.y[0], sol.t)])
    return sol.t[::-1], (zt(sol.t) + h)[::-1]


def discrete_noadv(dx, eps, level_last):
    """D-Flow FM's steady no-advection equations (see the module docstring)."""
    x = np.linspace(0.0, x_bl, int(round(x_bl / dx)) + 1)
    z = np.empty_like(x)
    z[-1] = level_last
    for i in range(len(x) - 2, -1, -1):
        f = lambda zi: zi - z[i + 1] - dx * (Q / section(zi - zt(x[i]), eps)["K"]) ** 2
        z[i] = brentq(f, z[i + 1], z[i + 1] + 5.0, xtol=1e-13, rtol=1e-15)
    return x, z


if __name__ == "__main__":
    print(__doc__)
    print(f"inputs: b = {b:.6f} m, B = {B:.1f} m, H = {H:.6f} m, Q = {Q:.1f} m3/s, n = {n}, "
          f"x_bl = {x_bl:.1f} m, level_bl = {level_bl:.4f} m, thalweg slope S0 = {S0:.6e}")
    out = {}
    runs = [("energy", "alpha", 0.0), ("energy", "one", 0.0), ("momentum", "one", 0.0),
            ("momentum", "beta", 0.0), ("energy", "beta", 0.0), ("energy", "zero", 0.0),
            ("momentum", "one", 1e-3), ("energy", "alpha", 1e-3), ("energy", "zero", 1e-3),
            ("momentum", "one", 1e-2), ("momentum", "one", 1e-1)]
    for form, which, eps in runs:
        x, z = integrate(form, which, eps)
        key = f"{form}_{which}_eps{eps:g}"
        out[key] = dict(x=x.tolist(), water=z.tolist())
        print(f"{key:>28}: level at x = 0: {z[0]:.6f} m; at x = 181.5 km: "
              f"{np.interp(181500.0, x, z):.6f} m")
    json.dump(out, open(os.path.join(HERE, "gvf_profiles.json"), "w"))
    print("wrote gvf_profiles.json")
