# The odd-even bed mode of one backward-Euler step: linear analysis

Evaluated by `linear_model.py` (output `linear_model_output.txt`); checked against the solver on a
uniform reach by `diag_d_uniform.py`.

## Model

A wide channel of fixed width b, discharge Q, depth h over the thalweg z, cells of length L.

- Flow, the standard step with weight psi on the upper node (`_energy_atoms`; psi = 1/2 without the
  fit, the fitted `_fitted_psi` with it):
  z_j + E_j - z_{j+1} - E_{j+1} = L [psi S_j + (1 - psi) S_{j+1}].
  Linearized about uniform flow: e = dE/dh (1 - Fr^2 in a rectangular channel in bank),
  s = -dS/dh ((10/3) S / h for Manning in a wide channel).
- Load per unit channel width at a node, q(h) at fixed discharge, m = d ln q / dh (Engelund-Hansen,
  q ~ R^(10/3) S^(5/2), with Manning at fixed discharge: m = -5/h).
- Face (`_faces`, rule "law"): ln q_F,j = ln q_j + (w_a/2)(ln q_j - ln q_{j-1}) + (w_b/2)(ln q_{j+1} - ln q_j),
  w_a = theta (1 - kappa)/2, w_b = theta (1 + kappa)/2 (`_face_kappa` = 0: Fromm), theta = 1, or
  2 (1 - psi) with the fit. The law being a power law of what is carried, this holds for the load
  to first order.
- Exner on the channel alone (share 0 in bank, exchange left out: Xi = 0 changes the measured G
  by < 3 %, diag_d_switches.py): (1 - lambda) L dz_j/dt = -(q_F,j - q_F,j-1).

## Fourier mode z_j = Z r^j

Energy: h_hat = -(1 - r) Z / D(r),  D(r) = e (1 - r) + L s (psi + (1 - psi) r).

Face: q_F_hat = q m h_hat Phi(r),  Phi(r) = 1 + (w_a/2)(1 - 1/r) + (w_b/2)(r - 1).

Exner: dZ/dt = -sigma(r) Z,

    sigma(r) = -q m (1 - 1/r)(1 - r) Phi(r) / ((1 - lambda) L D(r)).

Odd-even, r = -1 (Phi(-1) = 1 + w_a - w_b = 1 - kappa theta):

    sigma = -4 q m (1 - kappa theta) / ((1 - lambda) L [2 e + L s (2 psi - 1)])
          = 20 q / (h (1 - lambda) L [2 (1 - Fr^2) + L s (2 psi - 1)])    (in bank, kappa = 0).

Backward Euler: G = 1 / (1 + sigma dt).

So the odd-even bed mode is damped and never turned over (0 < G < 1) at every dt, cell length
and face weight with kappa theta < 1, if and only if m < 0 (the load falls as the depth rises, at
fixed discharge) and 2 e + L s (2 psi - 1) > 0. In bank and subcritical (e > 0, psi >= 1/2) both
hold. Limits: cells short against the backwater length (L s << e): sigma = 10 q / (h (1 - lambda) e L),
the water surface flat over the bumps; long cells with the fit (psi -> 1): sigma = 6 q / ((1 - lambda)
S L^2) = 4 D / L^2 with D = (3/2) q / ((1 - lambda) S), the diffusivity of a normal-flow bed with
q ~ S^(3/2). The fit lowers sigma (psi > 1/2 enlarges the bracket): at L = 100 m, 9.1e-6 against
1.2e-5 /s.

Fails: where e < -(L s / 2)(2 psi - 1). At psi = 1/2 that is e < 0: supercritical flow, or the
divided section just over its banks (diag_kink.py: e = -0.11 at y = 1 cm on Beaver Creek). There
sigma < 0, the mode grows in time, and a step with sigma dt < -1 turns it over.

## The step's real-space roots

The same step, as a response in space to a change forced at one node (the junction's fill): a
mode rho^j solves 1/dt + sigma(rho) = 0,

    rho^2 (1 - lambda) L D(rho) / dt = -q m (rho - 1)^2 rho Phi(rho),

a quartic. As dt -> 0 its roots are 0 (twice) and 1/A, A = (e - (1 - psi) L s)/(e + psi L s) the
flow's departure ratio (docs/note-stability-limit); as dt -> infinity, 1 (twice) and the two roots
of rho Phi(rho) = 0, (w_b/2) rho^2 + (1 + w_a/2 - w_b/2) rho - w_a/2 = 0, one of which is negative
whenever w_a w_b > 0. A negative root alternates. On Beaver Creek in bank the face's root is
-4.3 (no fit) and -6.0 (fit) at dt = 0.1 yr (a forced change passed upstream turned over and cut to
1/4 and 1/6 per cell), and A = -0.07 (no fit), +0.07 (fit): both die within a cell or two. Just over
the banks (0 < y < 3 cm) A = -0.47 to -0.99 without the fit and -0.2 to -0.6 with it: the flow passes
a departure node to node turned over and barely cut, and the depth's response to an odd-even bed,
-2 / (2 e + L s (2 psi - 1)), is up to 55 times the bed's (y = 2 cm, psi = 1/2). The linear range is
then fractions of a millimeter, and the bank top's kink in the load (diag_kink.py) takes over.
