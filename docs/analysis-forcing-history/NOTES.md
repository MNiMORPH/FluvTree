# Forcing changed between calls keeps the BDF2 history

IN PROGRESS

Branch `feature/forcing-history` (worktree `~/models/FluvTree-forcing`), from
`feature/door3` at 30778f1. Python `/home/awickert/anaconda3/bin/python`,
`PYTHONPATH=src`.

## The problem

`LongProfileSolver._restart_where_changed` (src/fluvtree/solvers/base.py) drops the
BDF2 history network-wide before a step when anything it reads from the network has
changed since the last step: the reach read (Q, B, head Q_s_0 / S0), x_bl, z_bl,
water_surface_bl, the static source; and (FiniteVolumeSolver with rock) uplift,
rock K and the rock law's discharge. A coupler that sets base level, discharge or
a source every step through the BMI therefore gets backward Euler every step.

## The decisive run, before the change

`order.py` (this folder): a sand reach on the FiniteVolumeSolver, one forcing
varying smoothly, set on the network before every `evolve(nt=1, dt)` at its value
at the step's end. Pre-change code is a `git archive 30778f1 src` copy in the
scratchpad.

    PYTHONPATH=<scratchpad>/before/src python order.py > order_before.out

Result (`order_before.out`): first order for every forcing (ratio 2.0 per
halving); the coupler's base level differs from `evolve(base_level=f)` by 1.4e-2
m at T/80.

    base level: largest change of z over T 1.853 m; |z_ref(T/1280) - z_ref(T/2560)| 4.39e-04 m
      dt = T/10   error 1.1127e-01 m  |coupler - base_level=f| 8.8e-02 m
      dt = T/20   error 5.5709e-02 m  ratio 2.00  order 1.00  |coupler - base_level=f| 5.0e-02 m
      dt = T/40   error 2.7671e-02 m  ratio 2.01  order 1.01  |coupler - base_level=f| 2.7e-02 m
      dt = T/80   error 1.3616e-02 m  ratio 2.03  order 1.02  |coupler - base_level=f| 1.4e-02 m
    discharge: largest change of z over T 0.424 m; |z_ref(T/1280) - z_ref(T/2560)| 2.38e-04 m
      dt = T/10   error 6.1933e-02 m
      dt = T/20   error 3.1327e-02 m  ratio 1.98  order 0.98
      dt = T/40   error 1.5259e-02 m  ratio 2.05  order 1.04
      dt = T/80   error 7.4346e-03 m  ratio 2.05  order 1.04
    source: largest change of z over T 0.139 m; |z_ref(T/1280) - z_ref(T/2560)| 9.52e-05 m
      dt = T/10   error 2.5082e-02 m
      dt = T/20   error 1.2312e-02 m  ratio 2.04  order 1.03
      dt = T/40   error 6.0551e-03 m  ratio 2.03  order 1.02
      dt = T/80   error 2.9653e-03 m  ratio 2.04  order 1.03
    all: largest change of z over T 1.865 m; |z_ref(T/1280) - z_ref(T/2560)| 4.42e-04 m
      dt = T/10   error 1.0907e-01 m
      dt = T/20   error 5.6294e-02 m  ratio 1.94  order 0.95
      dt = T/40   error 2.7463e-02 m  ratio 2.05  order 1.04
      dt = T/80   error 1.3607e-02 m  ratio 2.02  order 1.01

(The before reference is itself first order: its spread between T/1280 and T/2560,
at most 4.4e-4 m, is 3 % of the smallest error in the table.)

Two earlier versions of the reach were discarded before this one: with a head
slope S0 equal to the bed slope the discharge does not move the bed at all, and
over T = 2000 yr (40 diffusive times) the reach is quasi-static and the
discharge's error is at rounding.
