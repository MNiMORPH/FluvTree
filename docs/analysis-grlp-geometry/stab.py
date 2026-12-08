"""(1) decay of small bed perturbations about a uniform steady GRLP profile vs linear theory;
   (2) step reduction of discharge downstream of a point: monotone relaxation and the geometry before/after;
   (3) sensitivity dlnQs/dlnS with width frozen (paper's MPM + Manning-Strickler), vs 7/6 with width free."""
import numpy as np, grlp
from geom import build, geom, CASES, YR
c = CASES['B_uniformQ200']
lp = build(c); lp.evolve_threshold_width_river(nt=400, dt=1e13); zss = lp.z.copy()
L = lp.x_ghost_downstream - lp.x[0]
kap = 7/6.*lp.k_Qs*lp.intermittency*lp.Q[0]*c['S0']**(1/6.)/(lp.B[0]*(1-lp.lambda_p))
print(f"(1) LINEAR DECAY. case B: Q={lp.Q[0]} B={lp.B[0]} S0={c['S0']} L={L} dx={c['dx']}; kappa=(7/6)k_Qs I Q S^(1/6)/(B(1-lambda_p)) = {kap:.5g} m2/s")
print("    perturbation a*cos((m+1/2) pi (x-x0)/L), a = 0.1 m; run for t = 1/(kappa k^2) in 400 steps; expected amplitude ratio exp(-1) = %.4f" % np.exp(-1))
for m in (0, 1, 5, 20, 60):
    k = (m+.5)*np.pi/L; mode = np.cos(k*(lp.x-lp.x[0]))
    l2 = build(c); l2.z[:] = zss + 0.1*mode; l2.set_Qs_input_upstream(l2.Qs0)
    S_ = -np.gradient(l2.z, l2.x)
    t = 1/(kap*k**2); l2.evolve_threshold_width_river(nt=400, dt=t/400)
    amp = np.sum((l2.z-zss)*mode)/np.sum(mode*mode)
    print(f"    m={m:3d} wavelength={2*np.pi/k/1e3:8.2f} km  min local S at t=0: {S_.min():.5f} (steady {c['S0']})  t={t/YR:10.4g} yr  amplitude ratio={amp/0.1:.4f}  max|z-zss| after={np.abs(l2.z-zss).max():.4g} m")

print("\n(2) DISCHARGE STEP: Q reduced by 30 % (analyst's choice) downstream of the midpoint, case B otherwise.")
l3 = build(c); l3.z[:] = zss; l3.set_Qs_input_upstream(l3.Qs0)
Q = l3.Q.copy(); mid = len(Q)//2; Q[mid:] *= 0.7; l3.set_Q(Q=Q)
lf = build(c); lf.set_Q(Q=Q.copy()); lf.set_Qs_input_upstream(lf.Qs0); lf.evolve_threshold_width_river(nt=600, dt=1e13); zf = lf.z.copy()
Teq = L**2/kap
def show(tag, l):
    Ss, h, b = geom(l, 0.0); i, j = mid-20, mid+20
    Qs = l.k_Qs*l.Q*np.abs(Ss)**(7/6.)
    d = l.z - zf
    print(f"    {tag:14s} up(x={l.x[i]/1e3:.0f}km): S={Ss[i]:.5f} h={h[i]:.3f} b={b[i]:.1f} Qs={Qs[i]:.5f} | down(x={l.x[j]/1e3:.0f}km): S={Ss[j]:.5f} h={h[j]:.3f} b={b[j]:.1f} Qs={Qs[j]:.5f} | max|z-z_final|={np.abs(d).max():.4g} m, min(z-z_final)={d.min():.4g}, max={d.max():.4g}")
show('t=0+', l3); t = 0
for f in (1e-3, 1e-2, 1e-1, 1, 10):
    T = f*Teq; l3.evolve_threshold_width_river(nt=300, dt=(T-t)/300); t = T; show(f't={f:g} T_eq', l3)
print(f"    predicted final slope ratio down/up = (1/0.7)^(6/7) = {(1/0.7)**(6/7.):.4f}")

print("\n(3) FROZEN-WIDTH SENSITIVITY at the GRLP equilibrium point (Q=200, S=0.005, D=0.05; b frozen at its threshold value)")
R = 1.65; g = lp.g; D = 0.05; Qw = 200.; S0 = 0.005
b0 = lp.k_b*Qw*S0**(7/6.)/D**1.5
def Qs_fixed(S, b):
    # Q = 8.1 (h/(6.8 D))^(1/6) sqrt(g h S) b h  -> h ; tau* = h S/(R D); Wong-Parker
    h = (Qw/(b*8.1*(6.8*D)**(-1/6.)*np.sqrt(g*S)))**(3/5.)
    ts = h*S/(R*D)
    return b*lp.phi*np.sqrt(R*g)*D**1.5*max(ts-lp.tau_star_c, 0)**1.5, h, ts
q0, h0, ts0 = Qs_fixed(S0, b0)
print(f"    b0={b0:.2f} m, h={h0:.4f} m, tau*={ts0:.5f} (target 1.2*0.0495={1.2*0.0495:.5f}), Qs_fixed={q0:.5f} vs k_Qs Q S^(7/6)={lp.k_Qs*Qw*S0**(7/6.):.5f}")
e = 1e-4
print(f"    dlnQs/dlnS, width frozen = {(np.log(Qs_fixed(S0*(1+e), b0)[0])-np.log(Qs_fixed(S0*(1-e), b0)[0]))/(2*e):.3f} ; width free = 7/6 = {7/6:.3f}; analytic (7/10)(3/2)(1+eps)/eps = {0.7*1.5*1.2/0.2:.3f}")
for fS in (0.9, 0.8, 0.77, 0.75):
    q, h, ts = Qs_fixed(S0*fS, b0)
    print(f"    slope x{fS}: frozen-width Qs/Qs0 = {q/q0:.4f} (tau*/tau*c = {ts/lp.tau_star_c:.4f}); free-width Qs/Qs0 = {fS**(7/6.):.4f}; free-width b/b0 = {fS**(7/6.):.4f}, h/h0 = {1/fS:.4f}, (b h)/(b h)0 = {fS**(1/6.):.4f}")
print(f"    slope factor at which frozen-width transport stops: (1/1.2)^(10/7) = {(1/1.2)**(10/7.):.4f}")
