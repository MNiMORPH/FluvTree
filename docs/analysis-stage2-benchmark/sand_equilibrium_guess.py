"""AW, 2026-11-27: "Sand-bed channels are generally very dynamic. If you need a first
guess, a good first guess is generally whatever the next equilibrium is."
Trial on the failing case (sand, supply doubled, Xi = 1, solver at db1a23d): the
first guess of a step is the solution of a longer step from the same old state
(which lies near the next equilibrium), stepped down by fours to the target step.
Printed per stage: step length, converged or not, Newton iterations, lowest bank
height / flow depth over the nodes, width at the head [m].
"""
import sys, warnings, time, numpy as np

from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
from scipy.sparse.linalg import spsolve
class G(E):
    """Trial: when Newton from the old state fails, start again from a bankfull
    channel on the old valley-mean bed (bank height = old flow depth), before
    halving the step."""
    retried=0; rescued=0
    def _newton(self, dt, tol, max_iter, start=None):
        n=self._n
        if start is None:
            out=self._iterate(self.z_t.copy(),self.z_f.copy(),self.h.copy(),self.b.copy(),dt,tol,max_iter)
            if out[4]: return out
            G.retried+=1
            B=self._Bn; mean=(self.b*self.z_t+(B-self.b)*self.z_f)/B
            H=self.h.copy(); zf=mean+self.b*H/B; zt=zf-H
            out2=self._iterate(zt,zf,self.h.copy(),self.b.copy(),dt,tol,max_iter)
            if out2[4]: G.rescued+=1; return out2
            return out
    def _iterate(self, zt, zf, h, b0, dt, tol, max_iter):
        n=self._n; old=(self.z_t,self.z_f,self.b)
        res,b,J=self._reduced(zt,zf,h,b0,old,dt,True); self.last_iterations=0
        if res is None: return zt,zf,h,b0,False,np.inf
        norm=np.max(np.abs(res))
        for k in range(int(max_iter)):
            if norm<tol: break
            step=spsolve(J,-res)
            if not np.all(np.isfinite(step)): break
            damp,improved=1.0,False
            for _ in range(30):
                zt2,zf2,h2=zt+damp*step[:n],zf+damp*step[n:2*n],h+damp*step[2*n:]
                if np.all(h2>0):
                    res2,b2,_=self._reduced(zt2,zf2,h2,b,old,dt,False)
                    if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2))<norm: improved=True; break
                damp*=0.5
            if not improved: break
            zt,zf,h=zt2,zf2,h2; res,b,J=self._reduced(zt,zf,h,b2,old,dt,True); norm=np.max(np.abs(res)); self.last_iterations=k+1
        return zt,zf,h,b,norm<tol,norm
r=RIVERS["sand"]
print("Trial: first guess from the solution of a longer step (towards the next equilibrium), then shorter ones")
for dt_yr in (25.0,5.0,1.0,0.3):
    s_=G(net(r,2.0),r["c"],Xi=1.0,k_w=k_w_for_widening_time(r,1e-6))
    t0=time.time(); guess=(s_.z_t.copy(),s_.z_f.copy(),s_.h.copy(),s_.b.copy()); line=[]
    long=dt_yr
    while long<200: long*=4
    d=long
    while True:
        out=s_._iterate(*guess,d*YR,1e-6,50)
        H=out[1]-out[0]
        line.append(f"{d:g} yr: {'ok' if out[4] else 'FAIL'} it {s_.last_iterations} min H/h {(H/out[2]).min():.3f} head b {out[3][0]:.0f}")
        if not out[4] or d<=dt_yr*1.0001: break
        guess=out[:4]; d=max(d/4,dt_yr)
    print(f"target dt={dt_yr}: "+" | ".join(line)+f"  [{time.time()-t0:.1f}s]")
