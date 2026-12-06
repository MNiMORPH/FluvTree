"""
The balance of lateral bed-load fluxes at a bank toe, and what it gives for the
Tofelde-type channels (AW, 2026-12-06: can lateral transport towards the banks
hold a bed at about six times threshold? "I intuit that we would expect rapid
widening.").

Two lateral fluxes of bed load on a bed that rises sideways at dz/dy:
  diffusion, down the gradient of the streamwise flux q:  -l_d dq/dy
  gravity, down the bed:                                   -(q / mu) dz/dy
With the stress as the depth (theta = theta_0 (1 - z / h_0)) and
q ~ (theta - theta_c)^m, on the first rise of the bank:
  dq/dy = -q m theta_0 / (h_0 (theta - theta_c)) dz/dy
so diffusion carries grains UP the bank and gravity DOWN it, in the ratio
  R = diffusion / gravity = m (lambda / h_0) / (1 - theta_c / theta_0),  lambda = mu l_d.
R >= 1: the bank is fed as fast as it is drained and can stand. R < 1: a net flux
down the bank, into the channel: the bank retreats.
The bank stands where 1 - theta_c/theta_0 <= m lambda / h_0.

Inputs:
  lambda = 0.12 D: the decay height of bed-load flux with bed elevation in a
    laminar flume (Abramian et al. 2019, AS READ BY AN AGENT, THREADS.md C2; not
    read by me).
  h_0 / D and theta_0 / theta_c: the laminar estimate of EQUILIBRIUM.md for the
    reference state (8 D; stage 5.7), and the scan's thread (4.4 mm = 31 D).
  m = 1.5 (Meyer-Peter and Mueller form) and 1 (the number of moving grains is
    linear in theta - theta_c: Lajeunesse et al. 2010, abstract, read by me).
Retreat rate of a bank where R << 1: the gravity flux, q_x |dz/dy| / mu, with
  |dz/dy| / mu taken as 1 (a bank near its angle of repose; an assumption),
  over the bank height: c = q_x / H, q_x = Qs (solids) / b.
Run: python balance.py
"""
D = 144e-6
lam = 0.12 * D
print(__doc__)
print("%-34s %6s %6s %5s | %8s | %s" % ("case", "h0/D", "stage", "m", "R", "excess stress at which the bank stands: theta_0/theta_c - 1"))
for lab, hD, stage in (("Tofelde reference, laminar estimate", 8.0, 5.7), ("scan thread relief 4.4 mm", 4.4e-3 / D, 5.7),
                       ("same depth, Parker's 1.2", 8.0, 1.2)):
    for m in (1.5, 1.0):
        R = m * (lam / (hD * D)) / (1.0 - 1.0 / stage)
        x = m * lam / (hD * D)
        print("%-34s %6.1f %6.1f %5.1f | %8.4f | %.4f" % (lab, hD, stage, m, R, x / (1.0 - x)))
qs = 3.209e-6      # m2/s, solids per unit width, Ctrl_2 reference (equilibria.out, section 5)
for H in (4.4e-3, 0.044):
    c = qs / H
    print("retreat of one bank %.1f mm high at q_x = %.3g m2/s: %.2g m/s = %.1f cm/min; both banks widen a 30-cm channel by half in %.1f min" % (
        H * 1e3, qs, c, c * 6000, 0.15 / (2 * c) / 60))
