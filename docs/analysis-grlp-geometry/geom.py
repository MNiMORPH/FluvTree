"""GRLP diagnostic geometry along steady and transient profiles. Read-only use of grlp."""
import numpy as np, grlp, sys
np.set_printoptions(linewidth=200)
YR = 3.15576e7

CASES = {
 # name: dict(x0, L, nx, Q spec, B spec, S0 at inlet, D)   -- all chosen by the analyst (not from data)
 'A_paper_test': dict(x0=1e4, dx=500., nx=180, kQ=1.43e-5, PQ=7/4.*0.7, kB=25., PB=0.2, S0=0.015, D=0.05),
 'B_uniformQ200': dict(x0=1e4, dx=500., nx=200, kQ=200., PQ=0., kB=1000., PB=0., S0=0.005, D=0.05),
 'C_Qgrows_20to335': dict(x0=1e4, dx=500., nx=180, kQ=20*1.43e-5*1.2386, PQ=7/4.*0.7, kB=100., PB=0.2, S0=0.008, D=0.05),
}

def build(c):
    lp = grlp.LongProfile()
    lp.set_intermittency(1.0)
    lp.basic_constants(); lp.bedload_lumped_constants(); lp.set_hydrologic_constants()
    lp.set_x(dx=c['dx'], nx=c['nx'], x0=c['x0'])
    lp.set_z(S0=-c['S0'], z1=0.0)
    lp.set_A(k_xA=1.0)
    if c['PQ'] == 0:
        lp.set_Q(Q=c['kQ']); lp.P_xQ = 0.
    else:
        lp.set_Q(k_xQ=c['kQ'], P_xQ=c['PQ']); lp.P_xQ = c['PQ']
    if c['PB'] == 0:
        lp.set_B(B=c['kB']*np.ones(lp.x.shape))
    else:
        lp.set_B(k_xB=c['kB'], P_xB=c['PB'])
    lp.set_niter(4)
    lp.set_z_bl(0.0)
    lp.Qs0 = lp.k_Qs * lp.Q[0] * c['S0']**(7/6.)
    lp.set_Qs_input_upstream(lp.Qs0)
    lp.set_uplift_rate(0.0)
    lp.D = c['D']
    return lp

def geom(lp, z_bl):
    """signed slope incl. base-level point; h, b from the paper's Eqs. 9 and 16 (code constants)."""
    x = np.r_[lp.x, lp.x_ghost_downstream]; z = np.r_[lp.z, z_bl]
    Ss = (-np.gradient(z, x))[:-1]
    S = np.abs(Ss)
    R = (lp.rho_s-lp.rho)/lp.rho
    h = R*(1+lp.epsilon)*lp.tau_star_c*lp.D/S
    b = lp.k_b*lp.Q*S**(7/6.)/lp.D**1.5
    return Ss, h, b

def pool_depth(zt):
    """max depth of closed depression along a profile: downstream running max of elevation minus elevation"""
    rmax = np.maximum.accumulate(zt[::-1])[::-1]   # highest point downstream of each node
    return (rmax - zt).max()

def report(tag, lp, z_bl, ref=None):
    Ss, h, b = geom(lp, z_bl)
    x, z, B = lp.x, lp.z, lp.B
    zt = z - h
    relief = z.max() - min(z.min(), z_bl)
    adv_z = (np.diff(z) > 0).sum(); adv_t = (np.diff(zt) > 0).sum()
    Lbw = h/np.abs(Ss)                       # backwater length h/S
    LS = np.abs(Ss)/np.abs(np.gradient(Ss, x)+1e-300)  # slope-variation length S/|dS/dx|
    out = dict(Smin=np.abs(Ss).min(), Smax=np.abs(Ss).max(), hmin=h.min(), hmed=np.median(h), hmax=h.max(),
               bmin=b.min(), bmed=np.median(b), bmax=b.max(), b_over_h_min=(b/h).min(), b_over_B_max=(b/B).max(),
               relief=relief, hmed_over_relief=np.median(h)/relief,
               n_adverse_z=adv_z, n_adverse_thalweg=adv_t, pool_z=pool_depth(np.r_[z, z_bl]), pool_thalweg=pool_depth(zt),
               void_bh_over_B_max=(b*h/B).max(), Lbw_over_LS_max=(Lbw/LS).max(), Lbw_med_km=np.median(Lbw)/1e3)
    s = f"{tag:38s}"
    for k, v in out.items(): s += f" {k}={v:.4g}"
    print(s)
    if ref is not None:
        z0, h0, b0 = ref
        dx = np.gradient(x)
        dz = z - z0
        Vacc = np.sum(B*np.abs(dz)*dx)                 # valley storage change the model accounts for (bulk volume, |.|)
        Vvoid = np.sum(np.abs(b*h - b0*h0)*dx)         # change in channel void b*h (bulk)
        Vbank = np.sum((B-np.minimum(b,B))*np.abs(h-h0)*dx)  # floodplain rebuild if bank top must track z_bed + h
        Vvoid_net = np.sum((b*h - b0*h0)*dx); Vacc_net = np.sum(B*dz*dx); Vbank_net=np.sum((B-np.minimum(b,B))*(h-h0)*dx)
        print(f"{'':38s}   VOLUMES m3 (bulk, integrated over x): accounted sum(B|dz|dx)={Vacc:.4g} (net {Vacc_net:.4g});"
              f" void sum|d(bh)|dx={Vvoid:.4g} (net {Vvoid_net:.4g}), ratio void/accounted={Vvoid/Vacc:.4g};"
              f" bank sum((B-b)|dh|dx)={Vbank:.4g} (net {Vbank_net:.4g}), ratio bank/accounted={Vbank/Vacc:.4g};"
              f" median ratio excluding 5 nodes nearest outlet: bank {np.sum(((B-np.minimum(b,B))*np.abs(h-h0)*dx)[:-5])/np.sum((B*np.abs(dz)*dx)[:-5]):.4g}")
    return Ss, h, b

def run_case(name, c):
    print("\n" + "="*30, name, c)
    lp = build(c)
    print(f"constants: k_b={lp.k_b:.4g} k_qs={lp.k_qs:.4g} k_Qs={lp.k_Qs:.4g} eps={lp.epsilon} tau*c={lp.tau_star_c} lambda_p={lp.lambda_p} I={lp.intermittency} D={lp.D} m")
    print(f"x: {lp.x[0]:.0f}..{lp.x[-1]:.0f} m, base-level point x={lp.x_ghost_downstream:.0f}; Q: {lp.Q[0]:.4g}..{lp.Q[-1]:.4g} m3/s; B: {lp.B[0]:.4g}..{lp.B[-1]:.4g} m; Qs0={lp.Qs0:.4g} m3/s; S0={c['S0']}")
    lp.evolve_threshold_width_river(nt=400, dt=1e13)   # spin-up to steady state
    zss = lp.z.copy()
    lp.compute_diffusivity(); kap = np.mean(lp.diffusivity); L = lp.x_ghost_downstream-lp.x[0]
    Teq = L**2/kap
    print(f"steady: mean diffusivity kappa={kap:.4g} m2/s, L={L:.0f} m, T_eq=L^2/kappa={Teq/YR:.4g} yr of continuous bankfull flow (I=1)")
    Ss, h0, b0 = report('steady', lp, 0.0)
    idx = [0, len(lp.x)//4, len(lp.x)//2, 3*len(lp.x)//4, len(lp.x)-1]
    print("   along-profile steady  x_km, z, S, h, b, z-h, B :")
    for i in idx: print(f"     {lp.x[i]/1e3:7.1f} {lp.z[i]:9.2f} {Ss[i]:.5f} {h0[i]:7.3f} {b0[i]:8.2f} {lp.z[i]-h0[i]:9.2f} {lp.B[i]:7.1f}")
    # check grlp's own geometry functions agree
    lp.compute_Q_s(); lp.compute_channel_width(); lp.compute_flow_depth()
    print(f"   check vs lp.compute_channel_width/flow_depth: max rel diff b {np.max(np.abs(lp.b/b0-1)):.2e}, h {np.max(np.abs(lp.h/h0-1)):.2e}")
    ref = (zss, h0, b0)
    fr = [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]
    def transient(label, setup, z_bl):
        lp2 = build(c); lp2.z[:] = zss; lp2.set_Qs_input_upstream(lp2.Qs0)
        lp2.set_z_bl(0.0); lp2.evolve_threshold_width_river(nt=5, dt=1e13)  # re-settle (no-op if consistent)
        print(f"   [{label}] restart check: max|z - z_steady| = {np.max(np.abs(lp2.z-zss)):.2e} m")
        setup(lp2)
        report(f'{label} t=0+ (no step)', lp2, z_bl, ref)
        t = 0.
        for f in fr:
            T = f*Teq; n = 100
            lp2.evolve_threshold_width_river(nt=n, dt=(T-t)/n); t = T
            report(f'{label} t={f:g} T_eq', lp2, z_bl, ref)
    for dzbl in c.get('bl', [5., 20.]):
        transient(f'BL rise +{dzbl:g} m', lambda l, d=dzbl: l.set_z_bl(d), dzbl)
        transient(f'BL fall -{dzbl:g} m', lambda l, d=dzbl: l.set_z_bl(-d), -dzbl)
    transient('Qs supply x2', lambda l: l.set_Qs_input_upstream(2*l.Qs0), 0.0)
    transient('Qs supply x0.5', lambda l: l.set_Qs_input_upstream(0.5*l.Qs0), 0.0)

if __name__ == '__main__':
    names = sys.argv[1:] or list(CASES)
    for n in names: run_case(n, CASES[n])
