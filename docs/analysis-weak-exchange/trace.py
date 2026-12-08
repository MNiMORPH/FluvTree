import sys, time, warnings, numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src'); sys.path.insert(0,'/home/awickert/models/FluvTree-backwater/tests')
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR=T.YR
def run(Xi, factor, dt_yr, nsteps=2, budget=20.0):
    s = E(T._net(factor), T.GRAVEL, Xi=Xi)
    calls=[]; t0=time.time()
    orig=s._newton
    def newton(dt,tol,mi):
        if time.time()-t0>budget: raise TimeoutError
        r=orig(dt,tol,mi); calls.append((dt/YR, r[3], r[4], s.last_iterations)); return r
    s._newton=newton
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for _ in range(nsteps): s.evolve(1, dt_yr*YR)
        status="done"
    except TimeoutError: status="TIMEOUT"
    except Exception as e: status="EXC %s: %s"%(type(e).__name__, e)
    ok=[c for c in calls if c[1]]; bad=[c for c in calls if not c[1]]
    H=s.z_f-s.z_t
    print(f"Xi={Xi:<5} f={factor} dt={dt_yr:>6}yr {status:8s} newton calls={len(calls)} ok={len(ok)} failed={len(bad)} "
          f"min dt ok={min([c[0] for c in ok],default=float('nan')):.3g} first fail: {bad[0] if bad else None}  H/h min,max={np.min(H/s.h):.3f},{np.max(H/s.h):.3f} b={s.b.min():.1f}..{s.b.max():.1f}")
if __name__=="__main__":
    for f in (2.0,0.5):
        for Xi in (1.0,0.3,0.1,0.03,0.0):
            run(Xi,f,250)
