"""Which flux needs the taper?  The run of diagnose.py (gravel test river, supply
doubled, Xi = 0.01, 1-yr target step halved on a failed solve) with the tapered law
(Wong and Parker with the tail of exponent 7.5) on some of the three places where
the solver takes a load from the closure, and the sharp Wong and Parker law on the
others:
  f  the load of the flow over the floodplain
  c  the load of the channel's bed
  n  the load of the bank zone, which the narrowing of the width law subtracts
     from the channel's (stress lower by 1 + epsilon)
Argument 1: the places that get the taper, e.g. "f", "cn", "fcn" (all), "-" (none).
Argument 2: wall-time budget [s].
Argument 3 (optional): the widening time of the banks [yr] (default 1e-6, at which
the channel is held at its bank threshold: the near-threshold channel of GRLP).
The initial channel is found with the sharp law in every case (the two laws are the
same at the channel's stress; they differ in the bank zone, where the taper would
lower the narrowing rate at the start by 19 %).
Prints the time reached, steps, failed solves, the time of the first failed solve,
and the state of the head cell at 1, 2, 5 yr and at the end.
"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

places, budget = sys.argv[1], float(sys.argv[2])
T_w = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
Xi, target, t_end = 0.01, 1.0, 2000.0
r = RIVERS["gravel"]
sharp = GravelClosure(D=r["c"].D)
taper = GravelClosure(D=r["c"].D, transport_law="wong_parker_tapered")


class Mixed(GravelClosure):
    """In EvolvingChannelSolver._section the closure's load is asked for three
    times, in this order: floodplain, channel bed, bank zone."""
    live, call = False, 0

    def _unit_sediment_discharge(self, R_h, S):
        self.call += 1
        key = {1: "f", 2: "c", 3: "n"}.get(self.call) if self.live else None
        return (taper if key is not None and key in places else sharp)._unit_sediment_discharge(R_h, S)


c = Mixed(D=r["c"].D)
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, T_w))
section = s._section
def counted(*a, **k):
    c.call = 0
    out = section(*a, **k)
    assert not c.live or c.call == 3, "the order of calls in _section has changed"
    return out
s._section = counted
c.live = True
print(__doc__.split("Argument 1")[0].strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())
sec0 = section(s.h, s.z_f - s.z_t, s.b)
print("widening time %g yr; initial channel: width %.3f m, depth %.4f m, bank stress over its threshold %.6f, load %.6g m3/s (supply %.6g)" % (
    T_w, s.b[0], s.h[0], c.rho * c.g * s.h[0] * sec0["S"][0] / (1 + c.epsilon) / s._tau_c, sec0["Qc"][0], s._supply.sum()))
t, dt, t0, steps, fails, first, marks = 0.0, target, time.time(), 0, 0, None, [1.0, 2.0, 5.0]
def head():
    H = s.z_f - s.z_t
    return "t %.3f yr: head channel width %.2f m, bank height %.4f m (%.1f grains), depth %.4f m; cells with bank at one grain %d" % (
        t, s.b[0], H[0], H[0] / c.D, s.h[0], int((H <= c.D * (1 + 1e-6)).sum()))
status = "reached the end"
while t < t_end * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    zt, zf, h, b, ok, norm = s._newton(dt * YR, 1e-6, 50)
    if not ok:
        fails += 1; first = t if first is None else first; dt *= 0.5
        if dt < target / 2 ** 20: status = "no step down to %.2e yr converges" % dt; break
        continue
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
    s._finish_step(); t += dt; steps += 1
    if marks and t >= marks[0]:
        print("  " + head()); marks.pop(0)
    dt = min(2.0 * dt, target, t_end - t) if t < t_end else dt
print("  " + head())
print("taper on '%s': %s at %.3f yr after %d steps and %d failed solves, %.0f s; first failed solve at %s" % (
    places, status, t, steps, fails, time.time() - t0, "none" if first is None else "%.3f yr" % first))
