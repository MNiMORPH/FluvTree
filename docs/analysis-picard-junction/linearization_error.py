"""Linearization error of the Picard face flux on the synthetic hanging junction (drop 40 m, floor 30 m below, smooth).
Per iterate: the flux each face is predicted to carry by the Picard linear model at the solved iterate,
F_lin = cond_g(Z) (z_u - z_d) + kgp(Z) (z_u - Z_u), against the true flux F(z) = Q_s(S(z)) g(h_u(z)) there. Prints the
faces with the largest |F_lin - F| and their slopes and cover before and after."""
import sys, numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from synthetic import build
from iterate_variants import split, YR
dt = float(sys.argv[1]) * YR if len(sys.argv) > 1 else 1.0 * YR
proj = len(sys.argv) > 2 and sys.argv[2] == 'proj'
rn, sv = build(drop=40.0, relief=30.0, rough=0.0)
z0 = np.concatenate(sv._pull_z()); fl = sv._read_floor(); H = sv.floor_scale
Vh = sv.geometry.storage_volume(z0)
def flux_parts(z):
    S, Bv = sv._face_slope_width(z); keep = (sv._fu >= 0) & (S > 0)
    K = np.zeros(len(S)); K[keep] = sv._face_flux_law(sv._fQ[keep], S[keep], Bv[keep])
    up = np.maximum(sv._fu, 0); h = np.maximum(z[up] - fl[up], 0)
    g = np.where(sv._fu >= 0, -np.expm1(-h / H), 1.0)
    with np.errstate(all='ignore'):
        cond = np.where(keep, K / (S * sv._fdx), 0.0)
    kgp = np.where(sv._fu >= 0, K * np.exp(-h / H) / H, 0.0)
    return S, K, g, cond * g, kgp
Z = z0.copy()
for k in range(8):
    A, b = sv._assemble_faces(split(sv, Z), dt, split(sv, z0), 1.0, z0, Vh, fl, None)
    zn = spsolve(A, b)
    if proj: zn = np.maximum(zn, np.minimum(fl, z0))
    S0_, K0, g0, cg0, kgp0 = flux_parts(Z); S1, K1, g1, cg1, kgp1 = flux_parts(zn)
    u = np.maximum(sv._fu, 0); d = np.where(sv._fd >= 0, sv._fd, 0)
    zd = np.where(sv._fd >= 0, zn[d], sv.z_bl); zd0 = np.where(sv._fd >= 0, Z[d], sv.z_bl)
    Flin = cg0 * (zn[u] - zd) + kgp0 * (zn[u] - Z[u]); Ftrue = K1 * g1
    Flin[sv._fu < 0] = 0; Ftrue[sv._fu < 0] = 0
    e = np.abs(Flin - Ftrue); j = np.argsort(-e)[:3]
    print(f'it {k}: max|dz| {np.max(np.abs(zn - Z)):8.2f} m; nodes below floor {np.sum(zn < fl - 1e-9)}')
    for f in j:
        print(f'   face {sv._fu[f]:2d}->{sv._fd[f]:2d}: F_lin {Flin[f]:11.1f}  F_true {Ftrue[f]:11.1f}  | S {S0_[f]:+.5f} -> {S1[f]:+.5f};'
              f' cover {Z[u[f]] - fl[u[f]]:7.2f} -> {zn[u[f]] - fl[u[f]]:7.2f} m; kgp-term {kgp0[f] * (zn[u[f]] - Z[u[f]]):11.1f}')
    Z = zn
