"""GRLP threshold geometry (W&S 2019 Eqs. 9, 16) evaluated at the slope that Parker et al. (2007) Eqs. 10a-c
give for each (Q, D), compared with Parker et al.'s empirical bankfull width and depth. Not fitted to each other."""
import numpy as np, grlp
lp = grlp.LongProfile(); lp.basic_constants(); lp.bedload_lumped_constants(); g = lp.g; R = 1.65
print(f"GRLP: k_b={lp.k_b:.4g}, h = R(1+eps)tau*c D/S with R={R}, eps={lp.epsilon}, tau*c={lp.tau_star_c}; Parker07: B~=4.63 Qh^0.0667, H~=0.382 Qh^0.0004, S=0.101 Qh^-0.344, Qh=Q/(sqrt(g D) D^2), B~=g^.2 B/Q^.4")
print(" Q[m3/s]  D[m]   S_P07     B_P07[m] H_P07[m] | b_GRLP[m] h_GRLP[m] | b ratio  h ratio | tau*bf_P07=H S/(R D)")
for Q in (10., 100., 1000.):
    for Dg in (0.02, 0.05, 0.1):
        Qh = Q/(np.sqrt(g*Dg)*Dg**2)
        S = 0.101*Qh**-0.344; B = 4.63*Qh**0.0667*Q**0.4/g**0.2; H = 0.382*Qh**0.0004*Q**0.4/g**0.2
        b = lp.k_b*Q*S**(7/6.)/Dg**1.5; h = R*(1+lp.epsilon)*lp.tau_star_c*Dg/S
        print(f" {Q:7.0f} {Dg:5.2f} {S:9.5f} {B:8.1f} {H:8.2f} | {b:8.1f} {h:8.2f} | {b/B:7.2f} {h/H:7.2f} | {H*S/(R*Dg):.4f}")
print("exponents at fixed Q, varying S through D (Parker07): dlnB/dlnS, dlnH/dlnS, dlnD/dlnS:")
# S ~ D^(2.5*0.344), B ~ D^(-2.5*0.0667), H ~ D^(-2.5*0.0004)
e = 2.5*0.344
print(f"   dlnD/dlnS = {1/e:.3f}; dlnB/dlnS = {-2.5*0.0667/e:.3f}; dlnH/dlnS = {-2.5*0.0004/e:.4f};  GRLP at fixed D: dlnb/dlnS = {7/6:.3f}, dlnh/dlnS = -1;  GRLP with D following Parker07: dlnb/dlnS = {7/6-1.5/e:.3f}, dlnh/dlnS = {1/e-1:.3f}")
