"""Weak exchange under aggradation: does a channel fill, the valley floor steepen,
and the notch cut back in?  (AW, 2026-11-27)

Rivers of tests/test_dynamic_against_base.py, supply doubled, banks responding in
1e-6 yr, k_n = 8 Xi. Arguments: river, Xi, target step [yr], end [yr], wall-time
budget [s]. The step is halved when a solve fails (down to target / 2**20) and
doubled after a success, up to the target; nothing else is changed in the solver.

Per line (printed when the count of notch cells changes, and at times spaced by a
factor 1.25): time [yr]; step taken [yr]; Newton iterations of that step; failed
solves since the last line; cells at the notch (bank height at one grain) and the
first and last of them; cells that were a notch at some earlier time and are not
now (reopened); lowest bank height / flow depth over the cells that are not a
notch; valley-floor slope between cells 0 and 5 over its starting value; width of
the head channel [m]; Shields stress of the flow over the head cell's floodplain
over the threshold of motion of the closure as it is in the library (0 where the
floodplain is dry).

Optional sixth argument, the transport law (AW, 2026-11-28: is the threshold of
motion what stops the gravel run once a channel has filled?). `no_threshold`: the
load goes as the Shields stress to the 3/2 with no threshold. `smooth`: the excess
stress x = tau* - tau*_c is replaced by (x + sqrt(x**2 + d**2)) / 2 with
d = 0.1 tau*_c (my value), which keeps the threshold and takes out its corner. In
both, the banks keep their threshold, and the supply is set to twice the load of
the initial channel under that law. Any other name is a law of
../analysis-threshold-literature/laws.py (tail7.5, tail14.2, gamma3.69, gamma7.49,
parker1990, wilcock_crowe), with the same treatment of banks and supply.
"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

name, Xi, target, t_end, budget = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
law = sys.argv[6] if len(sys.argv) > 6 else "library"
r = RIVERS[name]; c = r["c"]
tau_c_library = getattr(c, "tau_star_c", np.nan)
if law != "library":
    import copy, types
    if law not in ("no_threshold", "smooth"):
        sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-threshold-literature')
        import laws
        LAW = laws.by_name(law)
    c = copy.copy(c)
    def unit(self, R_h, S, law=law):
        x = R_h * S / (self.R * self.D) - (0.0 if law == "no_threshold" else self.tau_star_c)
        if law == "no_threshold":
            excess = np.maximum(x, 0.0)
        elif law == "smooth":
            excess = 0.5 * (x + np.sqrt(x * x + (0.1 * self.tau_star_c) ** 2))
        else:
            return (self.R * self.g) ** 0.5 * self.D ** 1.5 * LAW(
                R_h * S / (self.R * self.D), phi=self.phi, tc=self.tau_star_c)
        return self.phi * (self.R * self.g) ** 0.5 * self.D ** 1.5 * excess ** 1.5
    c._unit_sediment_discharge = types.MethodType(unit, c)
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, 1e-6))
if law != "library":
    sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
    old = s._supply.sum()
    s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
    print(f"law {law}: supply set to twice the initial channel's load, {s._supply.sum():.6g} m3/s (library law: {old:.6g})")
print(__doc__)
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())
print(f"river {name}: D {c.D:g} m, Q {r['Q']:g} m3/s, valley {r['B']:g} m, slope {r['S0']:g}; supply x 2; Xi {Xi:g}; "
      f"target step {target:g} yr; end {t_end:g} yr; budget {budget:g} s; transport law: {law}\n")
X = r["X"]
def floor_slope():
    zm = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
    return (zm[0] - zm[5]) / (X[5] - X[0])
S_start = floor_slope()
def sheet():
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(s.h, Hp, s.b, s._Qn, s._Bn)
    if not y[0] > 0: return 0.0
    return R_f[0] * (s._Qn[0] / (K_c[0] + K_f[0])) ** 2 / (c.R * c.D) / tau_c_library
print(f"{'t':>9} {'dt':>9} {'it':>3} {'fail':>4} {'notch':>5} {'first..last':>11} {'reopened':>8} {'min H/h open':>12} {'slope/start':>11} {'b head':>8} {'sheet tau*/tau*_c':>17}")
t, dt, t0 = 0.0, target, time.time()
ever, fails, n_last, t_print, steps, total_fail = np.zeros(s._n, bool), 0, 0, target, 0, 0
status = "reached the end"
while t < t_end * (1 - 1e-12):
    if time.time() - t0 > budget:
        status = "wall-time budget spent"; break
    zt, zf, h, b, ok, norm = s._newton(dt * YR, 1e-6, 50)
    if not ok:
        fails += 1; total_fail += 1; dt *= 0.5
        if dt < target / 2 ** 20:
            status = "no step down to %.2e yr converges (residual %.1e m)" % (dt, norm); break
        continue
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
    s._finish_step(); t += dt; steps += 1
    H = s.z_f - s.z_t
    notch = H <= c.D * (1 + 1e-6)
    ever |= notch
    if notch.sum() != n_last or t >= t_print:
        idx = np.flatnonzero(notch)
        span = "%d..%d" % (idx[0], idx[-1]) if idx.size else "-"
        opn = (H / s.h)[~notch]
        print(f"{t:>9.3f} {dt:>9.2e} {s.last_iterations:>3} {fails:>4} {notch.sum():>5} {span:>11} {int((ever & ~notch).sum()):>8} "
              f"{opn.min() if opn.size else np.nan:>12.4f} {floor_slope() / S_start:>11.4f} {s.b[0]:>8.1f} {sheet():>17.4f}", flush=True)
        n_last, fails = int(notch.sum()), 0
        while t_print <= t: t_print *= 1.25
    dt = min(2.0 * dt, target, t_end - t) if t < t_end else dt
print(f"\n{status} at {t:.3f} yr after {steps} steps and {total_fail} failed solves, {time.time() - t0:.0f} s")
