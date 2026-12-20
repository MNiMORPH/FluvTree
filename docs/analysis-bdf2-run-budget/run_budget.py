"""Sediment budget over a run under BDF2, with a head supply and a uniform source.

Question (handoff issue log, 2026-11-27): a research runner found a run budget off by
1.1e-3 (relative) with BDF2 against 7.1e-13 with backward Euler. Is sediment lost?

What is read, per step: the storage change with the step's own time weights,
sum A (a z1 - b z0 + c zm), against dt (supply - export) + dt sum(A rate). Over the
run: the plain change V_N - V_0 against the summed fluxes, and the difference the
weights predict, sum_k sum A [(1 - a) D_k + c D_{k-1}] (DiffusionSolver.step_weights).

    PYTHONPATH=src python docs/analysis-bdf2-run-budget/run_budget.py
"""
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

warnings.simplefilter("ignore")
YR = 3.15576e7
C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
Q, S0, B = 300.0, 1.0e-4, 400.0
X = np.arange(0.0, 100e3 + 1.0, 2e3)
X_BL = X[-1] + 2e3
RATE = 1.0e-4 / YR                       # uniform source [m/s] of bed elevation
NT, DT = 200, 5 * YR

print("input: sand reach 100 km, 51 nodes, Q %g m3/s, S0 %g, valley %g m; supply 2x "
      "the flux at S0; source %.1e m/yr; %d steps of %g yr; tol 1e-11"
      % (Q, S0, B, RATE * YR, NT, DT / YR))
print("%-8s %-6s | worst step residual (rel) | plain run budget error (rel) | "
      "predicted by the weights (rel) | plain minus predicted (rel)" % ("mode", "scheme"))
for mode in ("capped", "valley"):
    for scheme in ("bdf2", "euler"):
        qs0 = 2.0 * float(C.sediment_discharge_capped(Q, S0, B) if mode == "capped"
                          else C.sediment_discharge_fixed_width(Q, S0, B))
        rn = build_network([[]], [[]], x=[X.copy()], z=[S0 * (X_BL - X)],
                           Q=[np.full(X.size, Q)], B=[np.full(X.size, B)], S0=S0,
                           x_bl=X_BL, z_bl=0.0, Q_s_0=qs0)
        sv = DiffusionSolver(rn, C, width_mode=mode)
        A = (1.0 - C.lambda_p) * sv._node_area
        outf = sv._fd[sv._fu >= 0] < 0
        zm = zn = rn.get_segment_field(0, "z").copy()
        z_start = zn.copy()
        worst, fluxes, predicted, d_prev = 0.0, 0.0, 0.0, np.zeros(X.size)
        for k in range(NT):
            if scheme == "euler":
                sv._zold2 = None            # restart: every step self-starting
            sv.evolve(nt=1, dt=DT, tol=1e-11, max_iter=2000,
                      source_rate=[np.full(X.size, RATE)])
            z1 = rn.get_segment_field(0, "z").copy()
            wt = sv.step_weights
            export = float(np.sum(sv.face_state()["Q_s"][outf]))
            rhs = DT * (qs0 - export) + DT * np.sum(A * RATE)
            lhs = np.sum(A * (wt["a"] * z1 - wt["b"] * zn + wt["c"] * zm))
            worst = max(worst, abs(lhs - rhs) / abs(rhs))
            fluxes += rhs
            d = z1 - zn
            predicted += np.sum(A * ((1.0 - wt["a"]) * d + wt["c"] * d_prev))
            zm, zn, d_prev = zn, z1, d
        stored = np.sum(A * (zn - z_start))
        print("%-8s %-6s | %.2e | %+.3e | %+.3e | %+.2e"
              % (mode, scheme, worst, (fluxes - stored) / stored, predicted / stored,
                 (fluxes - stored + predicted) / stored)
              + "   [weights a: %s]" % sorted(set(np.round(wt["a"], 6))))
