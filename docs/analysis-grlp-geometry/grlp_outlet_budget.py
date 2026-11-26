"""Independent check: does GRLP import sediment through its base-level node after a base-level rise?
Installed GRLP (editable, ~/models/GRLP, branch valley-realism, working tree with local changes)."""
import numpy as np, grlp
YR = 3.15e7
def build():
    lp = grlp.LongProfile(); lp.set_intermittency(1.0)
    lp.basic_constants(); lp.bedload_lumped_constants(); lp.set_hydrologic_constants()
    lp.set_x(dx=500., nx=200, x0=1e4); lp.set_z(S0=-0.005, z1=0.0); lp.set_A(k_xA=1.0)
    lp.set_Q(Q=200.); lp.set_B(B=1000. * np.ones(lp.x.shape)); lp.set_niter(4); lp.set_z_bl(0.0)
    lp.Qs0 = lp.k_Qs * lp.Q[0] * 0.005 ** (7 / 6.); lp.set_Qs_input_upstream(lp.Qs0); lp.set_uplift_rate(0.0)
    return lp
print("GRLP", grlp.__version__, grlp.__file__)
lp = build(); lp.evolve_threshold_width_river(nt=400, dt=1e13); zss = lp.z.copy()
dxn = np.gradient(lp.x)
print("uniform river: Q = 200 m3/s, B = 1000 m, supply slope 0.005, 200 nodes at 500 m, x_bl = %.0f m; Qs0 = %.5f m3/s; lambda_p = %.2f" % (lp.x_ghost_downstream if hasattr(lp, 'x_ghost_downstream') else np.nan, lp.Qs0, lp.lambda_p))
print("steady state: z at outlet node %.4f m, base level 0; slope there %.6f" % (zss[-1], (zss[-2] - zss[-1]) / 500.))
for label, dbl in (("base-level RISE of 20 m", 20.0), ("base-level FALL of 20 m", -20.0)):
    lp2 = build(); lp2.z[:] = zss; lp2.set_z_bl(dbl)
    t = 0.0
    print("---", label)
    for nsteps, dt in ((20, 0.5 * YR), (20, 5 * YR), (20, 50 * YR), (20, 500 * YR)):
        lp2.evolve_threshold_width_river(nt=nsteps, dt=dt); t += nsteps * dt
        dV = (1 - lp2.lambda_p) * np.sum(lp2.B * (lp2.z - zss) * dxn)          # solid volume gained by the reach [m3]
        supplied = lp2.Qs0 * t
        S_out = (lp2.z[-1] - dbl) / 500.0                                      # slope from the outlet node to base level (x spacing 500 m)
        Qs_out_now = np.sign(S_out) * lp2.k_Qs * lp2.Q[-1] * abs(S_out) ** (7 / 6.)
        print("  t = %8.0f yr: solid volume gained %.4e m3; supplied at the head %.4e m3; gained/supplied = %8.3f; outlet node z = %8.3f m (base level %+.0f m); slope to base level %+.3e; k Q S^(7/6) with that sign = %+.4e m3/s (supply %.4e)"
              % (t / YR, dV, supplied, dV / supplied, lp2.z[-1], dbl, S_out, Qs_out_now, lp2.Qs0))
