import sys, numpy as np
from trace import T, E, YR
from scipy.sparse.linalg import spsolve
def hist(Xi, factor, dt_yr, kmax=12):
    s=E(T._net(factor), T.GRAVEL, Xi=Xi); n=s._n; dt=dt_yr*YR
    zt,zf,h=s.z_t.copy(),s.z_f.copy(),s.h.copy()
    print(f"--- Xi={Xi} f={factor} dt={dt_yr} yr")
    for k in range(kmax):
        res,sec,J=s._system(zt,zf,h,s.z_t,s.z_f,dt,True)
        blk=np.abs(res).reshape(3,n); im=[int(np.argmax(b)) for b in blk]
        H=zf-zt
        print(f" it{k}: |Rt|={blk[0].max():.3e}@{im[0]} |Rf|={blk[1].max():.3e}@{im[1]} |G|={blk[2].max():.3e}@{im[2]}  minH={H.min():.3f} min(h-H)={np.min(h-H):.3e} max(h-H)={np.max(h-H):.3e} node0: zt-zt0={zt[0]-s.z_t[0]:.3e} zf-zf0={zf[0]-s.z_f[0]:.3e} h={h[0]:.4f} b={sec['b'][0]:.1f}")
        norm=np.abs(res).max()
        if norm<1e-6: break
        step=spsolve(J,-res); damp=1.0
        for _ in range(30):
            a=(zt+damp*step[:n], zf+damp*step[n:2*n], h+damp*step[2*n:])
            if np.all(a[2]>0):
                r2=s._system(*a,s.z_t,s.z_f,dt,False)[0]
                if np.all(np.isfinite(r2)) and np.abs(r2).max()<norm: break
            damp*=0.5
        else:
            print("   line search failed; full-step norm:", np.abs(s._system(zt+step[:n],zf+step[n:2*n],h+step[2*n:],s.z_t,s.z_f,dt,False)[0]).max() if np.all(h+step[2*n:]>0) else "h<0"); break
        print(f"   damp={damp:.3g} max|dzt|={np.abs(step[:n]).max():.3e} max|dzf|={np.abs(step[n:2*n]).max():.3e} max|dh|={np.abs(step[2*n:]).max():.3e}")
        zt,zf,h=a
hist(0.0,2.0,0.1); hist(0.0,2.0,250, kmax=6)
