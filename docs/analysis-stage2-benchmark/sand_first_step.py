import sys, numpy as np

from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
from scipy.sparse.linalg import spsolve
for name,years in (("sand",1e-2),("gravel",1e-4)):
    r=RIVERS[name]; c=r["c"]
    s=E(net(r,2.0),c,Xi=1.0,k_w=k_w_for_widening_time(r,years)); n=s._n; dt=0.1*YR
    old=(s.z_t,s.z_f,s.b); x=[s.z_t.copy(),s.z_f.copy(),s.h.copy(),s.b.copy()]
    res,_,J=s._system(*x,*old,dt,True); step=spsolve(J,-res)
    print(f"{name}: first Newton step of a 0.1-yr step; residual blocks at start {[('%.2e'%np.abs(res[i*n:(i+1)*n]).max()) for i in range(4)]}; step at node 0 (zt,zf,h,b) = {[('%.3e'%step[i*n]) for i in range(4)]}")
    print("   damp | R_t      R_f      G        R_b     | node 0: tau_beta/tau_c-1   h-H        widening*k_w   narrowing*k_n  [m/s]")
    for damp in (0,1e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.3,1.0):
        t=[x[i]+damp*step[i*n:(i+1)*n] for i in range(4)]
        r2,sec,_=s._system(*t,*old,dt,False)
        tb=c.rho*c.g*t[2][0]*sec["S"][0]/(1+c.epsilon)/c.critical_bank_stress()-1
        print(f"  {damp:6g} | "+" ".join("%.2e"%np.abs(r2[i*n:(i+1)*n]).max() for i in range(4))+f" | {tb:>12.3e} {t[2][0]-(t[1][0]-t[0][0]):>12.3e} {s.k_w*sec['widening'][0]:>12.3e} {s.k_n*sec['narrowing'][0]:>12.3e}")
