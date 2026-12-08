"""Stage 2, part A: the steady state of the dynamic model against the base model's.

For each river and each change of supply, the dynamic solver (Xi = 1, k_n = 8 Xi)
is run to a steady state at several widening coefficients. Its slope, width and
bank height are compared with
  (base)      the base model's steady state: the closure's self-formed channel
              carrying the supply;
  (predicted) the dynamic model's own steady state computed apart from the solver
              (rivers.dynamic_steady): bankfull, width law in balance, channel
              carrying the supply.
Columns: supply factor; widening time of the initial channel [yr] and k_w
[m/(Pa s)]; steps taken and the last step's largest change of the valley floor
[m]; then slope, width and bank height at the middle node as ratios to the base
model's; the largest difference over the nodes between the solver's slope, width
and bank height and the predicted ones, as fractions; bank height / flow depth
(range over nodes).
Slope of a node: (thalweg - thalweg of the node below) / spacing.
"""
import sys, time, warnings
import numpy as np
from rivers import RIVERS, YR, net, load, base_steady, dynamic_steady, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

for name, r in RIVERS.items():
    print(f"\n{name} river")
    print(f"{'supply':>6} {'T_w':>7} {'k_w':>10} {'steps':>5} {'last dz':>9} | {'S/base':>8} {'b/base':>8} {'H/base':>8} |"
          f" {'S err':>8} {'b err':>8} {'H err':>8} | H/h")
    dx = r["X"][1] - r["X"][0]
    for factor in (2.0, 0.5):
        Qs = load(r, factor)
        S_b, b_b, h_b = base_steady(r, Qs)
        for years in (1e-2, 1e-3, 1e-4, 1e-6):
            k_w = k_w_for_widening_time(r, years)
            try:
                s = EvolvingChannelSolver(net(r, factor), r["c"], Xi=1.0, k_w=k_w)
            except ValueError:
                print(f"{factor:>6} {years:>7g} {k_w:>10.3g}  refused at the start (no equilibrium width)")
                continue
            S_p, b_p, h_p = dynamic_steady(r, Qs, k_w / s.k_n)
            t0, steps, last = time.time(), 0, np.inf
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                while steps < 400 and last > 1e-7 and time.time() - t0 < 60:
                    z = s.z_f.copy()
                    s.evolve(1, 2e4 * YR)
                    steps += 1
                    last = np.max(np.abs(s.z_f - z))
            S = (s.z_t[:-1] - s.z_t[1:]) / dx
            H = s.z_f - s.z_t
            m = len(S) // 2
            print(f"{factor:>6} {years:>7g} {k_w:>10.3g} {steps:>5} {last:>9.1e} | {S[m] / S_b:>8.5f} "
                  f"{s.b[m] / b_b:>8.5f} {H[m] / h_b:>8.5f} | {np.max(np.abs(S / S_p - 1)):>8.1e} "
                  f"{np.max(np.abs(s.b / b_p - 1)):>8.1e} {np.max(np.abs(H / h_p - 1)):>8.1e} | "
                  f"{np.min(H / s.h):.5f}..{np.max(H / s.h):.5f}")
