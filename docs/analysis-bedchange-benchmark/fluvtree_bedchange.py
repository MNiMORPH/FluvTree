"""FluvTree side of the bed-change benchmark: fixed width, no floodplain (tier 1 of
docs/PLAN-simple-models-and-width-bridge.md).

FiniteVolumeSolver with GraduallyVariedFlow; the segment field b_engineered and the
valley width both equal to the channel width B_CH, so the channel fills its valley
(vertical walls) and the Exner balance stores sediment over B_CH.  Sand closure with
the hydraulic radius of the rectangular section (as D-Flow FM uses it).

River: Q = 12,000 m3/s, n = 0.035, D = 0.5 mm, initial bed z = S0 (x_bl - x) with
S0 = 1.5e-4, base level at x_bl = 202 km with bed z_bl = 0 (fixed), nodes from x = 0
every DX (2 km: 101 nodes to 200 km; 500 m: 404 nodes to 201.5 km).
Cases (the downstream water level is held at base level, x_bl):
  case0: level = normal depth h_n of the initial slope; supply Q_s,eq
  caseA: level = h_n + RISE; supply Q_s,eq
  caseB: level = h_n; supply 2 Q_s,eq
Q_s,eq = the closure's load at S0 and B_CH.
Output: fluvtree_<case>_dx<DX>.json with x, the bed and the water surface at the
output times, the change in stored SOLID volume ((1 - lambda_p) b dz summed, the
solver's stored_volume), and the solid volumes supplied and passed out.
Run: PYTHONPATH=../../src python fluvtree_bedchange.py [case0|caseA|caseB ...] [dx=2000 dx=500]
"""
import json, os, subprocess, sys, time, warnings
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure

HERE = os.path.dirname(os.path.abspath(__file__))
YR = 365.25 * 86400.0                     # Julian year (proposal; both models)
B_CH = 2419.839098914469                  # channel width of the flow cases (proposal)
Q, S0, X_BL = 12000.0, 1.5e-4, 202e3
RISE = 3.0                                # base-level rise of case A [m] (proposal)
TIMES = [1.0, 5.0, 20.0, 50.0, 200.0]     # output times [yr] (proposal)
DT = 0.05 * YR                            # step handed to evolve (it may substep)
CLOSURE = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True)


def setup(case, dx):
    c = CLOSURE
    h_n = float(c.flow_depth_fixed_width(Q, S0, B_CH))
    Qs_eq = float(c.sediment_discharge_fixed_width(Q, S0, B_CH))
    level = h_n + (RISE if case == "caseA" else 0.0)
    supply = Qs_eq * (2.0 if case == "caseB" else 1.0)
    x = np.arange(0.0, X_BL - 0.5 * dx, dx)
    rn = build_network([[]], [[]], x=[x], z=[S0 * (X_BL - x)], Q=[np.full(x.size, Q)],
                       B=[np.full(x.size, B_CH)], S0=S0, x_bl=X_BL, z_bl=0.0, Q_s_0=supply)
    rn.set_segment_field(0, "b_engineered", np.full(x.size, B_CH))
    hyd = GraduallyVariedFlow(water_level=level)
    solver = FiniteVolumeSolver(rn, c, hydraulics=hyd)
    return rn, solver, hyd, x, dict(h_n=h_n, Qs_eq=Qs_eq, level=level, supply=supply)


def run(case, dx):
    rn, s, hyd, x, p = setup(case, dx)
    z0 = np.concatenate(s._pull_z()).copy()
    h0, _ = hyd.solve(z0, s._valley_width(z0))
    V0 = s.stored_volume()
    out = dict(case=case, dx=dx, x=x.tolist(), x_bl=X_BL, b=B_CH, Q=Q, S0=S0, year_s=YR,
               lambda_p=CLOSURE.lambda_p, **p, times_yr=[0.0], bed=[z0.tolist()],
               water=[(z0 + h0).tolist()], stored_volume=[0.0], supplied=[0.0], passed_out=[0.0],
               solver_git=subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                                  cwd=HERE).decode().strip())
    t, sup, outv = 0.0, 0.0, 0.0
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        for T in TIMES:
            while t < T * YR - 1e-6 * YR:
                dt = min(DT, T * YR - t)
                fin, fout = s.boundary_fluxes()
                s.evolve(1, dt)
                fin2, fout2 = s.boundary_fluxes()
                # volumes through the boundaries over the step: trapezoid in time
                # (the solver's own BDF2 balance is checked by the stored volume)
                sup += 0.5 * (fin + fin2) * dt
                outv += 0.5 * (fout + fout2) * dt
                t += dt
            z = np.concatenate(s._pull_z())
            h = np.asarray(rn.get_segment_field(0, "h"), float)
            out["times_yr"].append(T); out["bed"].append(z.tolist())
            out["water"].append((z + h).tolist())
            out["stored_volume"].append(s.stored_volume() - V0)
            out["supplied"].append(sup); out["passed_out"].append(outv)
            print(f"{case} dx={dx:g} m: t = {T:g} yr; bed change max {np.max(z - z0):+.4f} m, "
                  f"min {np.min(z - z0):+.4f} m; stored solid volume {s.stored_volume() - V0:.6e} m3; "
                  f"supplied - out {sup - outv:.6e} m3; wall {time.time() - t0:.0f} s", flush=True)
    out["warnings"] = sorted(set(str(w.message)[:200] for w in wlist))
    json.dump(out, open(os.path.join(HERE, f"fluvtree_{case}_dx{int(dx)}.json"), "w"))
    for m in out["warnings"]:
        print("  warning:", m)


if __name__ == "__main__":
    print(__doc__)
    args = sys.argv[1:]
    cases = [a for a in args if a.startswith("case")] or ["case0", "caseA", "caseB"]
    dxs = [float(a.split("=")[1]) for a in args if a.startswith("dx=")] or [2000.0, 500.0]
    c = CLOSURE
    print(f"closure: D {c.D} m, n {c.n}, rho_s {c.rho_s}, rho {c.rho}, g {c.g}, lambda_p {c.lambda_p}, "
          f"hydraulic_radius {c.hydraulic_radius}; B_CH {B_CH} m; RISE {RISE} m; year {YR} s; "
          f"step {DT / YR} yr")
    for case in cases:
        for dx in dxs:
            run(case, dx)
