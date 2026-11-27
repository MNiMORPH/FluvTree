"""Stage 2, part B: a transient after a change of supply, three models.

  dynamic    EvolvingChannelSolver, Xi = 1, k_n = 8 Xi, fast widening (widening
             time of the initial channel 1e-6 yr), backward Euler
  FV         FiniteVolumeSolver: one elevation, normal flow, the closure's
             equilibrium width; run on backward Euler
  diffusion  DiffusionSolver: the GRLP / SRLP form (BDF2, Picard iteration)
All three take the same steps. A run of the dynamic solver that does not converge
(a warning, or 60 s without finishing) is reported as such. Columns: supply factor; step [yr] and number of
steps; change of the bed at the head in the FV model [m]; largest difference over
the nodes [m] of dynamic floodplain - FV bed, dynamic floodplain - diffusion bed,
and FV bed - diffusion bed; the same three for the valley-mean elevation of the
dynamic model (channel bed and floodplain weighted by their widths) in place of
its floodplain; dynamic width / FV width (range over nodes); bank height / flow
depth of the dynamic model (range).
"""
import time
import warnings
import numpy as np
from rivers import RIVERS, YR, net, x_bl, k_w_for_widening_time
from fluvtree.solvers import DiffusionSolver, FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

for name, r in RIVERS.items():
    print(f"\n{name} river")
    print(f"{'supply':>6} {'dt':>5} {'n':>4} {'head dz':>8} | {'dyn-FV':>7} {'dyn-dif':>7} {'FV-dif':>7} |"
          f" {'mean-FV':>7} {'mean-dif':>8} | b/b_FV            | H/h")
    k_w = k_w_for_widening_time(r, 1e-6)
    for factor in (2.0, 0.5):
        for dt_yr, nt in ((250.0, 8), (25.0, 80)):
            rn, rn1, rn2 = net(r, factor), net(r, factor), net(r, factor)
            dyn = EvolvingChannelSolver(rn, r["c"], Xi=1.0, k_w=k_w)
            fv, dif = FiniteVolumeSolver(rn1, r["c"]), DiffusionSolver(rn2, r["c"])
            t0, orig = time.time(), dyn._newton

            def budgeted(*args):
                if time.time() - t0 > 60:
                    raise TimeoutError
                return orig(*args)
            dyn._newton = budgeted
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error")
                    for k in range(nt):
                        dyn.evolve(1, dt_yr * YR)
                        fv._zold2 = None                               # backward Euler
                        fv.evolve(nt=1, dt=dt_yr * YR, step_control=False)
                        dif.evolve(nt=1, dt=dt_yr * YR)
            except (TimeoutError, RuntimeWarning) as e:
                print(f"{factor:>6} {dt_yr:>5g} {nt:>4}  the dynamic solver did not converge in step {k + 1} "
                      f"({type(e).__name__}; 60-s budget per run)")
                continue
            z1, z2 = rn1.get_segment_field(0, "z"), rn2.get_segment_field(0, "z")
            b1 = rn1.get_segment_field(0, "b")
            mean = (dyn.b * dyn.z_t + (r["B"] - dyn.b) * dyn.z_f) / r["B"]
            H = dyn.z_f - dyn.z_t
            d = lambda a, b: np.max(np.abs(a - b))
            print(f"{factor:>6} {dt_yr:>5g} {nt:>4} {z1[0] - r['S0'] * x_bl(r):>8.2f} | {d(dyn.z_f, z1):>7.3f} "
                  f"{d(dyn.z_f, z2):>7.3f} {d(z1, z2):>7.3f} | {d(mean, z1):>7.3f} {d(mean, z2):>8.3f} | "
                  f"{np.min(dyn.b / b1):.4f}..{np.max(dyn.b / b1):.4f} | {np.min(H / dyn.h):.4f}..{np.max(H / dyn.h):.4f}")
