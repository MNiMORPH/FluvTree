import sys, warnings, time, numpy as np

from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure
def first_step(r,dt_yr,years,label,factor=2.0):
    c=r["c"]
    try: s=E(net(r,factor),c,Xi=1.0,k_w=k_w_for_widening_time(r,years),k_n=0.0)
    except Exception as e: print(label,"refused/err",type(e).__name__,str(e)[:80]); return
    h=s.h[0]; t0=time.time(); log=[]; orig=s._newton
    def nw(dt,tol,mi):
        if time.time()-t0>12: raise TimeoutError
        o=orig(dt,tol,mi); log.append((dt/YR,o[4],s.last_iterations)); return o
    s._newton=nw
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); s.evolve(1,dt_yr*YR); st="done"
    except TimeoutError: st="TIMEOUT"
    ok=[l for l in log if l[1]]
    dx=r["X"][1]-r["X"][0]
    print(f"{label:<34} b {s.b[0]:8.1f} h {h:6.3f} backwater length/cell {h/r['S0']/dx:8.3f}  T_w={years:<6g} dt={dt_yr:<5} {st:8} solves {len(log):4d} first ok dt {ok[0][0] if ok else None}")
X1=np.linspace(0.0,100e3,101); X2=np.arange(0.0,200e3+1.0,2e3)
cases={
 "sand, S 1.5e-4 (as tested)": RIVERS["sand"],
 "sand, S 1.5e-3": dict(c=RIVERS["sand"]["c"],Q=12000.0,B=20000.0,S0=1.5e-3,X=X2),
 "sand, S 1.5e-4, cells 40 km": dict(c=RIVERS["sand"]["c"],Q=12000.0,B=20000.0,S0=1.5e-4,X=np.arange(0.0,4000e3+1.0,40e3)),
 "gravel, S 5e-3 (as tested)": RIVERS["gravel"],
 "gravel, S 5e-4, Q 1500": dict(c=RIVERS["gravel"]["c"],Q=1500.0,B=500.0,S0=5e-4,X=X1),
 "gravel, S 5e-3, cells 20 m": dict(c=RIVERS["gravel"]["c"],Q=100.0,B=500.0,S0=5e-3,X=np.linspace(0.0,2e3,101)),
}
for label,r in cases.items():
    for years,dt in ((1e-2,25.0),(1e-2,1.0)):
        first_step(r,dt,years,label)
