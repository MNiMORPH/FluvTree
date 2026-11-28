"""A taper on the widening law below the bank threshold (AW, 2026-11-28: "Could we
also apply a taper to this based on what we've done for the sediment transport
formula?").  The run of diagnose.py: gravel test river, Xi = 0.01 (k_n = 0.08), 1-yr
target step halved on a failed solve; supply twice the initial channel's load.
Arguments: transport law of GravelClosure; bank_taper_exponent (0 = none, the
sharp bank threshold); widening time of the banks [yr], which sets k_w as for the
self-formed channel of the initial slope; wall-time budget [s].
Prints the initial channel, then the time reached, the failed solves and the first
of them, and the head cell at 1, 2, 5, 20, 100, 500 yr and at the end.
"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

law, p, T_w, budget = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
Xi, target, t_end = 0.01, 1.0, 2000.0
r = RIVERS["gravel"]
c = GravelClosure(D=r["c"].D, transport_law=law)
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, T_w),
                          bank_taper_exponent=p if p > 0 else None)
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__.strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree)")
tb = c.rho * c.g * s.h[0] * sec0["S"][0] / (1 + c.epsilon) / s._tau_c
print("law %s; bank taper %s; widening time %g yr (k_w %.4g m/(Pa s)); k_n %g" % (law, p if p > 0 else "none", T_w, s.k_w, s.k_n))
print("initial channel: width %.3f m (GRLP's %.3f), depth %.4f m, bank stress over its threshold %.4f, load %.6g m3/s; supply %.6g m3/s" % (
    s.b[0], float(c.channel_width(r["Q"], r["S0"])), s.h[0], tb, sec0["Qc"][0], s._supply.sum()))
t, dt, t0, steps, fails, first, marks = 0.0, target, time.time(), 0, 0, None, [1.0, 2.0, 5.0, 20.0, 100.0, 500.0]
bmin = s.b.min()
def head():
    H = s.z_f - s.z_t
    sc = s._section(s.h, H, s.b)
    return "t %.3f yr: head width %.2f m, bank height %.1f grains, depth %.4f m, bank stress / threshold %.3f; narrowest channel %.2f m (cell %d); cells with bank at one grain %d, width at its floor %d" % (
        t, s.b[0], H[0] / c.D, s.h[0], c.rho * c.g * s.h[0] * sc["S_channel"][0] / (1 + c.epsilon) / s._tau_c,
        s.b.min(), s.b.argmin(), int((H <= c.D * (1 + 1e-6)).sum()), int((s.b == 2 * np.maximum(H, c.D)).sum()))
status = "reached the end"
while t < t_end * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    zt, zf, h, b, ok, norm = s._newton(dt * YR, 1e-6, 50)
    if not ok:
        fails += 1; first = t if first is None else first; dt *= 0.5
        if dt < target / 2 ** 20: status = "no step down to %.2e yr converges" % dt; break
        continue
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
    try:
        s._finish_step()
    except NotImplementedError as e:
        status = "stopped: " + str(e)[:60]; break
    t += dt; steps += 1; bmin = min(bmin, s.b.min())
    if marks and t >= marks[0]:
        print("  " + head()); marks.pop(0)
    dt = min(2.0 * dt, target, t_end - t) if t < t_end else dt
print("  " + head())
print("%s at %.3f yr after %d steps and %d failed solves, %.0f s; first failed solve at %s; narrowest channel of the run %.2f m" % (
    status, t, steps, fails, time.time() - t0, "none" if first is None else "%.3f yr" % first, bmin))
