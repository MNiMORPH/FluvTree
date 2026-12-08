"""Which change let the sand head channel stay open?  (AW, 2026-11-27)

Sand river of tests/test_dynamic_against_base.py, supply doubled, Xi = 1, k_n = 8,
banks responding in 1e-6 yr: the run of check_head_cell.py. The solver is the
committed one throughout; the parts of the arrival rule are switched off one at a
time in a subclass, each with its Jacobian terms, so that every run is solved the
same way:

  A  water returning to a channel brings its share of the floodplain's load
     (off: the floodplain's load stays on the floodplain)
  B  the supply at the head is divided as the head section's transport
     (off: the whole supply enters the head channel)
  C  water leaving a channel carries the concentration above its banks, Rouse
     (off: the channel's load stays in the channel)

A, B, C all off is the first arrival rule (solver to 7f14146).
Steps of 0.2 yr to 6 yr; a step that does not converge is halved, up to 6 times.
Per run: whether it reached 6 yr or where it stopped; over the run, the lowest
bank height / flow depth at the head cell and over all cells, with its time; the
number of cells whose bank came down to one grain (the notch) and of cells held at
the 2:1 width bound, at any time; at the end, H/h and width at the head, and the
largest Newton iteration count.
"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

r = RIVERS["sand"]; c = r["c"]


class Switched(EvolvingChannelSolver):
    A = B = C = True

    def _section(self, *a, **k):
        s = super()._section(*a, **k)
        if not self.B:
            s["share"] = 0.0 * s["share"]
        if not self.C:
            s["top"], s["lift"] = 0.0 * s["top"], 0.0 * s["lift"]
        return s

    def _arriving(self, s):
        a = super()._arriving(s)
        if not self.A:
            inner = self._inner
            fd = self._fd[inner]
            Qf_in = a["Qf_in"].copy()
            np.add.at(Qf_in, fd, (1.0 - a["keep"]) * a["Qfu"])
            was_back = a["back"]
            a.update(Qf_in=Qf_in, keep=np.ones_like(a["keep"]),
                     back=np.zeros_like(was_back),
                     lift=np.where(was_back, 0.0, a["lift"]))
        return a


def run(A, B, C, dt_yr=0.2, t_end=6.0, budget=240.0):
    s = Switched(net(r, 2.0), c, Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
    s.A, s.B, s.C = A, B, C
    t, t0 = 0.0, time.time()
    low_head, low_all, notch, at_bound, its = (1.0, 0.0), (1.0, 0.0, 0), set(), set(), 0
    status = "reached %.0f yr" % t_end
    while t < t_end - 1e-9:
        step, ok = dt_yr, False
        for _ in range(7):
            zt, zf, h, b, ok, norm = s._newton(step * YR, 1e-6, 50)
            if ok or time.time() - t0 > budget:
                break
            step *= 0.5
        if not ok:
            status = "STOPPED at %.3f yr (no step down to %.4f yr converges%s)" % (
                t, step, "; time budget" if time.time() - t0 > budget else "")
            break
        s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
        s._finish_step(); t += step
        its = max(its, s.last_iterations)
        H = s.z_f - s.z_t
        eta = H / s.h
        if eta[0] < low_head[0]: low_head = (eta[0], t)
        if eta.min() < low_all[0]: low_all = (eta.min(), t, int(eta.argmin()))
        notch |= set(np.flatnonzero(H <= c.D * (1 + 1e-6)).tolist())
        at_bound |= set(np.flatnonzero(s.b <= 2 * np.maximum(H, c.D) * (1 + 1e-6)).tolist())
    H = s.z_f - s.z_t
    print("A %-3s B %-3s C %-3s | %s" % (*("on" if v else "off" for v in (A, B, C)), status))
    print("     lowest H/h at head %.4f at %.1f yr; over all cells %.4f at %.1f yr (cell %d)"
          % (*low_head, *low_all))
    print("     cells that became a notch %d; cells held at the 2:1 width bound %d; most iterations in a step %d"
          % (len(notch), len(at_bound), its))
    print("     at the end (%.2f yr): head H/h %.4f, H %.4f m, width %.0f m; cells 1, 2: H/h %.4f, %.4f"
          % (t, H[0] / s.h[0], H[0], s.b[0], H[1] / s.h[1], H[2] / s.h[2]), flush=True)


print(__doc__)
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())
print("river: sand; D %.1e m, Q %.0f m3/s, valley %.0f m, slope %.1e; supply x 2; widening time 1e-6 yr\n"
      % (c.D, r["Q"], r["B"], r["S0"]))
for A, B, C in ((1, 1, 1), (1, 1, 0), (0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)):
    run(bool(A), bool(B), bool(C))
