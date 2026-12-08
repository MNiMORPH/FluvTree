"""Stage 3: the cases that failed, run again.

Gravel and sand rivers of tests/test_dynamic_against_base.py; supply raised
two-fold and five-fold; exchange from full to none; eight steps of 250 yr, and
(second block) eighty of 25 yr; banks responding in 1e-6 yr; k_n = 8 Xi.
Per run: whether it finished (30-s budget), sub-steps taken in all (8 or 80 means
that no step was shortened), the most Newton iterations in a solve;
'valley-wide' marks a run that the solver refuses because the channel has reached
its valley walls, which it does not yet support; then, at the
end: cells closed (bank height at one grain), the range over the nodes of bank
height / flow depth, the range of channel width [m], the rise of the floodplain
and of the thalweg at the head [m], and the relative error of the bed-material
budget of the last step (change of store against supply less outflow).
"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

def run(name, factor, Xi, dt_yr, nsteps, budget=20):
    r = RIVERS[name]
    s = EvolvingChannelSolver(net(r, factor), r["c"], Xi=Xi, k_w=k_w_for_widening_time(r, 1e-6))
    zf0, zt0 = s.z_f[0], s.z_t[0]
    t0, orig, sub, its, k = time.time(), s._newton, 0, 0, 0
    def nw(*a):
        if time.time() - t0 > budget:
            raise TimeoutError
        return orig(*a)
    s._newton = nw
    status = "finished"
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for k in range(nsteps):
                before = s.stored_volume()
                s.evolve(1, dt_yr * YR)
                sub += s.last_substeps; its = max(its, s.last_iterations)
                supplied, leaving = s.boundary_fluxes()
                change = s.stored_volume() - before
                err = abs(change - dt_yr * YR * (supplied - leaving)) / abs(change) if s.last_substeps == 1 else np.nan
    except TimeoutError:
        status = f"stopped in step {k + 1}"
    except NotImplementedError:
        status = f"valley-wide, step {k + 1}"      # the channel reached its valley walls
    H = s.z_f - s.z_t; q = H / s.h
    closed = int(np.sum(H <= 1.001 * r["c"].D))
    print(f"{name:6} x{factor:<3g} Xi={Xi:<6g} dt={dt_yr:<4g}: {status:18} sub-steps {sub:>4} iters {its:>2} | closed {closed:>3} "
          f"H/h {q.min():.4f}..{q.max():.3f} b {s.b.min():.3g}..{s.b.max():.4g} | head: z_f {s.z_f[0] - zf0:+.2f} z_t {s.z_t[0] - zt0:+.2f}"
          + (f" | budget error {err:.1e}" if status == "finished" else ""), flush=True)

for dt, n in ((250.0, 8), (25.0, 80)):
    print(f"\n{n} steps of {dt:g} yr")
    for name in ("gravel", "sand"):
        for factor in (2.0, 5.0):
            for Xi in (1.0, 0.3, 0.1, 0.03, 0.01, 0.001, 0.0):
                run(name, factor, Xi, dt, n)
