"""One backward-Euler step of the real case (or of any solver passed in) by several nonlinear iterations, measuring
the true residual every iterate. Residual: R(z) = A(z) z - b(z) from the solver's own face assembly at z (the cover
Newton terms cancel at the linearization point, so this is the nonlinear residual), reported in meters
(divided by the storage Jacobian). Variants:
  picard        the solver's iteration (lagged conductance, cover linearized in z_u)
  picard_lagg   cover factor g lagged too (no kgp term)
  relax<w>      Picard under-relaxed: z <- z + w (z_picard - z)
  <mode>_proj   iterate projected onto z >= min(floor, z^n) (a backward-Euler step cannot cross the floor)
  newtonpf      newton, but a projected Picard step whenever the line search fails (step < 1e-4)
  newtonmax     tangent only where p_eff > 1 (wall-bound); the lagged (secant) conductance where p_eff <= 1
  newton        exact face Jacobian, J = A(z) + (p_eff - 1) * cond_g on the face stencil, backtracking line search
"""
import sys, numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

YR = 3.15576e7


def split(sv, flat):
    return [flat[sv._starts[i]:sv._starts[i] + sv._lengths[i]].copy() for i in range(len(sv._segs))]


def residual(sv, z, dt, z0, Vhist, floor, td=1.0, src=None):
    """z0 is the flat elevation history folded into the RHS (z^n for Euler, b z^n - c z^(n-1) for BDF2), td the
    time-derivative diagonal, src the flat RHS source (defaults to z0)."""
    s = z0 if src is None else src
    A, b = sv._assemble_faces(split(sv, z), dt, split(sv, s), td, z0, Vhist, floor, None)
    J = sv.geometry.storage_jacobian(z)
    return (A @ z - b) / J, A, b


def p_eff(sv, z):
    """Local slope exponent d ln Q_s / d ln S on every face (central difference, relative step 1e-6)."""
    S, Bv = sv._face_slope_width(z)
    out = np.zeros(len(S))
    ok = (sv._fu >= 0) & (S > 0)
    e = 1e-6
    hi = sv._face_flux_law(sv._fQ[ok], S[ok] * (1 + e), Bv[ok])
    lo = sv._face_flux_law(sv._fQ[ok], S[ok] * (1 - e), Bv[ok])
    out[ok] = np.log(hi / lo) / np.log((1 + e) / (1 - e))
    return out


def newton_matrix(sv, A, z, dt, floor, pmax=False):
    """A + (p_eff - 1) * cond_g on each face's 2x2 stencil (rows scaled as in the assembly)."""
    S, Bv = sv._face_slope_width(z)
    keep = (sv._fu >= 0) & (S > 0)
    Qs = np.zeros(len(S)); Qs[keep] = sv._face_flux_law(sv._fQ[keep], S[keep], Bv[keep])
    with np.errstate(all='ignore'):
        cond = np.where(keep, Qs / (S * sv.sinuosity * sv._fdx), 0.0)
    if floor is not None and sv.floor_scale is not None:
        up = np.maximum(sv._fu, 0)
        cond = cond * np.where(sv._fu >= 0, -np.expm1(-np.maximum(z[up] - floor[up], 0) / sv.floor_scale), 1.0)
    pe = p_eff(sv, z) - 1.0
    extra = (np.maximum(pe, 0.0) if pmax else pe) * cond
    # exact one-sided cover derivative: the assembly's K g'(h) uses g' from above (1/H) even at h < 0, where g = 0 is
    # flat; remove it there (kill = K/H on faces whose upstream node is below the floor)
    kill = np.zeros(len(S))
    if floor is not None and sv.floor_scale is not None and getattr(sv, '_exact_gprime', False):
        up = np.maximum(sv._fu, 0)
        below = (sv._fu >= 0) & (z[up] < floor[up])
        kill[below] = Qs[below] / sv.floor_scale
    w = dt / ((1.0 - sv.lambda_p) * sv._node_area)
    J = sv.geometry.storage_jacobian(z)
    r, c, v = [], [], []
    for f in np.nonzero(keep & (extra != 0))[0]:
        u, d = sv._fu[f], sv._fd[f]; e = extra[f]
        r += [u]; c += [u]; v += [w[u] * e]
        if d >= 0:
            r += [u, d, d]; c += [d, u, d]; v += [-w[u] * e, -w[d] * e, w[d] * e]
    for f in np.nonzero(kill)[0]:
        u, d = sv._fu[f], sv._fd[f]
        r += [u]; c += [u]; v += [-w[u] * kill[f]]
        if d >= 0:
            r += [d]; c += [u]; v += [w[d] * kill[f]]
    if not r:
        return A
    r = np.array(r, int)
    return A + sparse.csr_matrix((np.array(v) * J[r], (r, np.array(c, int))), shape=A.shape)


def run(sv, z0, dt, mode, nit=60, floor=None, verbose=True, tol=1e-6, td=1.0, Vhist=None, zstart=None):
    """z0: flat elevation history (z^n for Euler; b z^n - c z^(n-1) for BDF2 with td = time_diag)."""
    if Vhist is None:
        Vhist = sv.geometry.storage_volume(z0)
    z = (z0 / td if zstart is None else zstart).copy(); hist = []
    proj = mode.endswith('_proj') and floor is not None
    lo = np.minimum(floor, z0 / td) if proj else None
    P = (lambda v: np.maximum(v, lo)) if proj else (lambda v: v)
    for k in range(nit):
        R, A, b = residual(sv, z, dt, z0, Vhist, floor, td)
        rn = np.max(np.abs(R)); hist.append(rn)
        if verbose:
            print(f'  {mode} it {k:2d}: max|R| {rn:.3e} m', end='')
        if rn < tol:
            if verbose: print('  converged')
            return z, hist, True
        if mode.startswith('newton'):
            Jn = newton_matrix(sv, A, z, dt, floor, pmax=mode.startswith('newtonmax'))
            dz = -spsolve(Jn, R * sv.geometry.storage_jacobian(z))
            a = 1.0
            while a > 1e-4:
                Rt = residual(sv, P(z + a * dz), dt, z0, Vhist, floor, td)[0]
                if np.linalg.norm(Rt) <= (1 - 1e-4 * a) * np.linalg.norm(R):
                    break
                a *= 0.5
            if a <= 1e-4 and mode.startswith('newtonpf'):
                # line search failed (non-Lipschitz flux at S -> 0+ for p < 1): take the projected Picard step
                zp = P(spsolve(A, b))
                Rp = residual(sv, zp, dt, z0, Vhist, floor, td)[0]
                if verbose: print(f', Picard fallback, max|dz| {np.max(np.abs(zp - z)):.3g} m')
                z = zp
                continue
            if verbose: print(f', step {a:g}, max|dz| {np.max(np.abs(a * dz)):.3g} m')
            z = P(z + a * dz)
        else:
            zp = spsolve(A, b)
            w = float(mode[5:].replace('_proj', '')) if mode.startswith('relax') else 1.0
            if verbose: print(f', max|dz| {np.max(np.abs(zp - z)):.3g} m')
            z = P(z + w * (zp - z))
    return z, hist, False


if __name__ == '__main__':
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    from real_case import build
    dt_yr = float(sys.argv[1]); modes = sys.argv[2].split(','); nit = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    for mode in modes:
        sv, rn, S, names, idx = build()
        z0 = np.concatenate(sv._pull_z()); floor = sv._read_floor()
        if mode == 'picard_lagg':
            sv.floor_scale_saved = sv.floor_scale
        z, h, ok = run(sv, z0, dt_yr * YR, mode, nit, floor, verbose=(len(modes) == 1))
        print(f'{mode:12s} dt {dt_yr:g} yr: converged {ok} in {len(h)} evaluations; max|R| first/last {h[0]:.3e} / {h[-1]:.3e} m;'
              f' min(z - floor) {np.min(z - floor):+.3f} m; max |z - z0| {np.max(np.abs(z - z0)):.2f} m')
