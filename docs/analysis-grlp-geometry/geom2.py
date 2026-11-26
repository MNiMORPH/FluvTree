"""Compact tables: geometry + volumes along GRLP transients; stability tests. Uses build/geom from geom.py."""
import numpy as np, sys
from geom import build, geom, pool_depth, CASES, YR
CASES['A_paper_test']['D'] = 0.02   # analyst's choice: D=0.05 gave b/h<1 for this small river (see out_geom.txt)
FR = [1e-4, 1e-3, 1e-2, 1e-1, 1.0]

def row(tag, lp, z_bl, ref, Teq, t):
    Ss, h, b = geom(lp, z_bl); x, z, B = lp.x, lp.z, lp.B; zt = z - h
    z0, h0, b0 = ref; dxn = np.gradient(x); dz = z - z0
    Vacc = np.sum(B*np.abs(dz)*dxn); Vvoid = np.sum(np.abs(b*h-b0*h0)*dxn); Vbank = np.sum((B-np.minimum(b,B))*np.abs(h-h0)*dxn)
    Vnet = np.sum(B*dz*dxn)
    Qout_cum = lp.Qs0*t - (1-lp.lambda_p)*Vnet     # cumulative sediment exported at outlet (m3 solid); <0 = import from base level
    r = lambda a: (a/Vacc if Vacc > 1e-3 else np.nan)
    print(f"{tag:22s} {t/Teq:7.0e} | {np.abs(Ss).min():9.3g} {h.max():8.3g} {b.min():8.3g} {(b/h).min():8.3g} | "
          f"{(np.diff(np.r_[z,z_bl])>0).sum():4d} {pool_depth(np.r_[z,z_bl]):7.3g} {(np.diff(zt)>0).sum():4d} {pool_depth(zt):8.3g} | "
          f"{Vacc:9.3g} {r(Vvoid):9.3g} {r(Vbank):9.3g} | {Qout_cum/(lp.Qs0*t) if t>0 else np.nan:8.3g}")

def run(name):
    c = CASES[name]; lp = build(c)
    lp.evolve_threshold_width_river(nt=400, dt=1e13); zss = lp.z.copy()
    lp.compute_diffusivity(); kap = np.mean(lp.diffusivity); L = lp.x_ghost_downstream-lp.x[0]; Teq = L**2/kap
    Ss, h0, b0 = geom(lp, 0.0); ref = (zss, h0, b0)
    relief = zss.max()
    print(f"\n=== {name} {c}\n    Q {lp.Q[0]:.4g}..{lp.Q[-1]:.4g} m3/s, B {lp.B[0]:.4g}..{lp.B[-1]:.4g} m, Qs0 {lp.Qs0:.4g} m3/s, I=1, lambda_p={lp.lambda_p}, kappa_mean {kap:.4g} m2/s, T_eq {Teq/YR:.4g} yr (continuous bankfull)")
    print(f"    STEADY: relief {relief:.4g} m; S {Ss.max():.4g}..{Ss.min():.4g}; h {h0.min():.3g}..{h0.max():.3g} m (median {np.median(h0):.3g}; median h/relief {np.median(h0)/relief:.3g}); b {b0.min():.4g}..{b0.max():.4g} m; b/h {(b0/h0).max():.3g}..{(b0/h0).min():.3g}; b/B max {(b0/lp.B).max():.3g}; "
          f"b*h/B max {(b0*h0/lp.B).max():.3g} m; backwater length h/S {(h0/Ss).min()/1e3:.3g}..{(h0/Ss).max()/1e3:.3g} km; thalweg z-h adverse nodes {(np.diff(zss-h0)>0).sum()}; "
          f"thalweg drop {(zss-h0)[0]-(zss-h0)[-1]:.4g} m vs z drop {zss[0]-zss[-1]:.4g} m; cross-section b*h {(b0*h0).min():.3g}..{(b0*h0).max():.3g} m2")
    print("    columns: forcing, t/T_eq | min|S|, max h [m], min b [m], min b/h | adverse-z nodes, z pool depth [m], adverse-thalweg nodes, thalweg (z-h) pool depth [m] | "
          "accounted sum(B|dz|dx) [m3 bulk], sum|d(bh)|dx / accounted, sum((B-b)|dh|)dx / accounted | cumulative outlet Qs export / supplied (negative = sediment imported through base-level node)")
    def transient(label, setup, z_bl):
        lp2 = build(c); lp2.z[:] = zss; lp2.set_Qs_input_upstream(lp2.Qs0); setup(lp2)
        row(label, lp2, z_bl, ref, Teq, 0.); t = 0.
        for f in FR:
            T = f*Teq; n = 200; lp2.evolve_threshold_width_river(nt=n, dt=(T-t)/n); t = T
            row(label, lp2, z_bl, ref, Teq, t)
    for d in (5., 20.):
        transient(f'BL rise +{d:g} m', lambda l, d=d: l.set_z_bl(d), d)
        transient(f'BL fall -{d:g} m', lambda l, d=d: l.set_z_bl(-d), -d)
    def sup(l, f):
        l.set_Qs_input_upstream(f*l.Qs0); l.Qs0 = f*l.Qs0
    transient('Qs supply x2', lambda l: sup(l, 2.), 0.0)
    transient('Qs supply x0.5', lambda l: sup(l, .5), 0.0)

for n in (sys.argv[1:] or CASES): run(n)
