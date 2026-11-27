"""Stage 3, step 0: where does the solver stop as the sand head channel fills?

Sand river of tests/test_dynamic_against_base.py, supply doubled, Xi = 1, k_n = 8,
banks responding in 1e-6 yr. Solver at the commit after db1a23d that differences the width through its root. Steps of 0.2 and of 0.1 yr, each
followed until a step fails to converge at the asked length (no halving here: the
first failure is the object).
Per line: time [yr]; head cell: bank height H [m], flow depth h [m], H/h, width b
[m], thalweg and floodplain [m]; Newton iterations. At the failure: the iteration
history (largest residual of each equation and its node, the damping accepted),
and the state of the first three cells at the last iterate.
"""
import sys, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

r = RIVERS["sand"]; c = r["c"]

def follow(dt_yr, t_end=float(sys.argv[1]) if len(sys.argv) > 1 else 3.0):
    s = EvolvingChannelSolver(net(r, 2.0), c, Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
    n, dt, t = s._n, dt_yr * YR, 0.0
    print(f"\nsteps of {dt_yr} yr")
    print(f"{'t':>5} {'H':>7} {'h':>7} {'H/h':>7} {'b':>7} {'z_t':>8} {'z_f':>8} {'it':>3}")
    while t < t_end - 1e-9:
        zt, zf, h, b, ok, norm = s._newton(dt, 1e-6, 50)
        if not ok:
            break
        s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
        s._finish_step(); t += dt_yr
        H = s.z_f - s.z_t
        print(f"{t:>5.1f} {H[0]:>7.4f} {s.h[0]:>7.4f} {H[0] / s.h[0]:>7.4f} {s.b[0]:>7.0f} {s.z_t[0]:>8.3f} {s.z_f[0]:>8.3f} {s.last_iterations:>3}")
    else:
        print("reached the end"); return
    print(f"the step from {t:.1f} to {t + dt_yr:.1f} yr does not converge. Its iteration:")
    old = (s.z_t, s.z_f, s.b)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    for it in range(50):
        blk = [np.abs(res[i * n:(i + 1) * n]).max() for i in range(3)]
        arg = [int(np.abs(res[i * n:(i + 1) * n]).argmax()) for i in range(3)]
        step = spsolve(J, -res); norm = np.abs(res).max(); damp = 1.0; ok = False; why = ""
        for _ in range(30):
            tr = [zt + damp * step[:n], zf + damp * step[n:2 * n], h + damp * step[2 * n:]]
            if np.all(tr[2] > 0):
                r2, b2, _ = s._reduced(*tr, b, old, dt, False)
                if r2 is None: why = "a cell's width equation has no root"
                elif np.all(np.isfinite(r2)) and np.abs(r2).max() < norm: ok = True; break
                else: why = "residual not reduced (%.2e)" % np.abs(r2).max()
            else: why = "a depth would be negative"
            damp *= 0.5
        if it < 6 or not ok or damp < 1e-3:
            print(f" it {it:>2}: R_t {blk[0]:.2e}@{arg[0]} R_f {blk[1]:.2e}@{arg[1]} G {blk[2]:.2e}@{arg[2]} | head H {(zf - zt)[0]:.4f} h {h[0]:.4f} b {b[0]:.0f} | "
                  f"step at head: z_t {step[0]:+.2e} z_f {step[n]:+.2e} h {step[2 * n]:+.2e} | damp {damp:.2g} {'ok' if ok else 'FAILS: ' + why}")
        if not ok or damp < 1e-6:
            break
        zt, zf, h = tr; res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
    sec = s._section(h, zf - zt, b)
    print(" last iterate, first three cells:")
    for i in range(3):
        tb = c.rho * c.g * h[i] * sec["S"][i] / (1 + c.epsilon) / c.critical_bank_stress() - 1
        print(f"  node {i}: H {(zf - zt)[i]:.4f} h {h[i]:.4f} b {b[i]:.0f} (old {s.b[i]:.0f}) S_f {sec['S'][i]:.3e} bank stress/threshold - 1 {tb:+.2e} "
              f"Qc {sec['Qc'][i]:.4f} Qf {sec['Qf'][i]:.4f} exchange {sec['X'][i] * s._Lcell[i]:.4f} m3/s; supply {s._supply[i]:.4f}")

for dt in (0.2, 0.1):
    follow(dt)
