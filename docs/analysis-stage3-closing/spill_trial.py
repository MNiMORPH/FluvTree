"""Trial, not in the solver: when more water leaves a channel than the layer above
its banks holds, take the water from the top of the column down, with its load.

As committed, the load that leaves is capped at the part above the bank top
(closure.load_above(eta)). Where a channel ends in a filled cell all of its water
leaves it, and the cap keeps nearly all of its load in a channel that no longer
exists. Trial: where the fraction of the channel's water that leaves exceeds the
upper layer's share, 1 - eta, the load that leaves is load_above(1 - fraction),
which equals the cap where the two meet and is the whole load where all of the
water leaves. (The Jacobian is left as committed, so it is inexact where the trial
branch acts.)

Arguments: river, Xi, end [yr], "committed" or "trial". Sand or gravel river of
the tests, supply doubled, banks responding in 1e-6 yr; steps of 1 yr, halved on a
failed solve and doubled back. Printed at the end: failed solves; the cells at the
notch; and for cells 0 to 13: bank height / flow depth, width, phi, Qc, Qf.
"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

name, Xi, t_end, mode = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
r = RIVERS[name]; c = r["c"]


class Trial(EvolvingChannelSolver):
    def _arriving(self, s):
        a = super()._arriving(s)
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]
        spill = a["capped"] & ~a["back"]
        if spill.any():
            R_c = self.closure.rho * 0 + s["R_c"][fu]
            more = self.closure.load_above(1.0 - a["leaves"], R_c, s["S"][fu])[0]
            out = np.where(spill, more, a["out"])
            Qf_in = a["Qf_in"].copy()
            np.add.at(Qf_in, fd, (out - a["out"]) * a["Qcu"])
            a.update(out=out, Qf_in=Qf_in)
        return a

    def _section(self, h, H, b, Q=None, B=None):
        s = super()._section(h, H, b, Q, B)
        Qn = self._Qn if Q is None else Q
        Bn = self._Bn if B is None else B
        s["R_c"] = self._flow(h, np.maximum(H, 0.0), b, Qn, Bn)[3]
        return s


cls = Trial if mode == "trial" else EvolvingChannelSolver
s = cls(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, 1e-6))
t, dt, nf, t0, ever = 0.0, 1.0, 0, time.time(), np.zeros(s._n, bool)
while t < t_end * (1 - 1e-12) and time.time() - t0 < 150 and dt > 1e-6:
    zt, zf, h, b, ok, norm = s._newton(dt * YR, 1e-6, 50)
    if not ok:
        dt *= 0.5; nf += 1; continue
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
    s._finish_step(); t += dt; dt = min(2 * dt, 1.0)
    ever |= (s.z_f - s.z_t) <= c.D * (1 + 1e-6)
H = s.z_f - s.z_t
sec = s._section(s.h, H, s.b)
notch = np.flatnonzero(H <= c.D * (1 + 1e-6))
print(f"{name}, Xi {Xi:g}, {mode}: at {t:.2f} yr (asked {t_end:g}), {nf} failed solves, {time.time() - t0:.0f} s; "
      f"notch cells now {notch.tolist()}; cells that were a notch and are not now {np.flatnonzero(ever & ~(H <= c.D * (1 + 1e-6))).tolist()}")
print("cell   H/h     b[m]    phi     Qc      Qf")
for i in range(14):
    print("%3d %6.3f %8.1f %6.3f %7.4f %7.4f" % (i, H[i] / s.h[i], s.b[i], sec["phi"][i], sec["Qc"][i], sec["Qf"][i]))
