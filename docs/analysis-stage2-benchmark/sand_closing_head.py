import sys, warnings, time, numpy as np

from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
def run(r,label,dt_yr,nsteps,Xi=1.0,factor=2.0,years=1e-6,budget=12):
    s=E(net(r,factor),r["c"],Xi=Xi,k_w=k_w_for_widening_time(r,years),k_n=8.0)
    t0=time.time(); log=[]; orig=s._newton
    def nw(dt,tol,mi):
        if time.time()-t0>budget: raise TimeoutError
        o=orig(dt,tol,mi); log.append((dt/YR,o[4],s.last_iterations)); return o
    s._newton=nw; k=0; Hh=[]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for k in range(nsteps): s.evolve(1,dt_yr*YR); Hh.append(((s.z_f-s.z_t)/s.h).min())
        st="done"
    except TimeoutError: st="TIMEOUT"
    ok=[l for l in log if l[1]]
    print(f"{label:<26} Xi={Xi:<4} dt={dt_yr:<6}: {st:8} solves {len(log):4d} failed {len(log)-len(ok):4d} | min over nodes of H/h after each finished step: {['%.3f'%v for v in Hh[:8]]}")
r=RIVERS["sand"]
print("A. step length, sand, supply doubled, Xi = 1, k_n = 8")
for dt,n in ((1000.0,4),(250.0,8),(100.0,8),(50.0,8),(25.0,8),(5.0,8),(1.0,8),(0.1,8)): run(r,"sand 2-km cells",dt,n)
print("B. stronger exchange (k_n held at 8), dt = 25 yr")
for Xi in (1.0,3.0,10.0,30.0): run(r,"sand 2-km cells",25.0,8,Xi=Xi)
print("C. longer cells (exchange per cell grows with cell length / width), dt = 25 yr")
for L in (2e3,10e3,40e3):
    rr=dict(r); rr["X"]=np.arange(0.0,100*L+1.0,L); run(rr,"sand %g-km cells"%(L/1e3),25.0,8)
