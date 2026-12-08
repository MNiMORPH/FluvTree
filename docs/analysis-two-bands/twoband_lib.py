"""
Helpers for the two-band analysis of the energy floor (`_energy_floor`).
Shared by the scripts in this directory; reads the solver, changes nothing in it.

n(h) = dE/dh + (psi(r) - 1/2) L s, as in tests/test_fixed_channel_flow.py
(`_stability_quantity`): raw n uses the specific energy with all of its velocity
head (`_floor_raw`); floored n uses the solver's own E from `_section` with the
option set.
"""
import numpy as np


def depth_grid(s, npts=4001, lo=0.05, hi=20.0):
    """Depths per node, rows from lo to hi times the in-bank critical depth
    (the range `_floor_depth` scans), log spaced: shape (npts, n)."""
    hc = ((s._Qn / s.b) ** 2 / s.g) ** (1.0 / 3.0)
    return hc[None, :] * np.logspace(np.log10(lo), np.log10(hi), npts)[:, None], hc


def raw_n(s, h, Hp):
    a, c = s._floor_parts(h, Hp, s.b)
    return a + c


def section_E(s, h, H):
    return s._section(h, H, s.b, rouse=False)["E"]


def floored_n(s, h, H):
    """n with the solver's own (possibly floored) E: as `_stability_quantity`."""
    d = 1e-6 * h
    dE = (section_E(s, h + d, H) - section_E(s, h - d, H)) / (2.0 * d)
    return dE + s._floor_parts(h, np.maximum(H, 0.0), s.b)[1]


def bands(hcol, below):
    """Intervals [h_lo, h_hi] of a column where ``below`` is True (grid resolution)."""
    out, k, m = [], 0, below.size
    while k < m:
        if below[k]:
            j = k
            while j + 1 < m and below[j + 1]:
                j += 1
            out.append((float(hcol[k]), float(hcol[j])))
            k = j + 1
        else:
            k += 1
    return out


def characterize(s, mu, grid=None):
    """Per node: raw bands with n < mu, h* from the solver, the stable band(s)
    below h*, whether the floored E differs from the raw E there, the least
    floored n over the grid and the depth where it is."""
    H = s.z_f - s.z_t
    Hp = np.maximum(H, 0.0)
    hg, hc = grid if grid is not None else depth_grid(s)
    saved = s._energy_floor
    s._energy_floor = None
    nr = np.array([raw_n(s, row, Hp) for row in hg])
    Er = np.array([section_E(s, row, H) for row in hg])
    s._energy_floor = mu
    hs, Es = s._floor_depth(Hp, s.b, mu)
    Ef = np.array([section_E(s, row, H) for row in hg])
    nf = np.array([floored_n(s, row, H) for row in hg])
    s._energy_floor = saved
    rows = []
    for j in range(s._n):
        bl = bands(hg[:, j], nr[:, j] < mu)
        neg = bands(hg[:, j], nr[:, j] < 0.0)
        # stable gaps below h*: grid points between two raw bands, below h*
        stable = (nr[:, j] >= mu) & (hg[:, j] < hs[j])
        changed = np.abs(Ef[:, j] - Er[:, j]) > 1e-12 * np.abs(Er[:, j])
        touched_stable = stable & changed
        # the middle stable band(s): stable, below h*, above the top of the lowest band
        mid = stable & (hg[:, j] > (bl[0][1] if len(bl) >= 2 else np.inf))
        dEmid = float(np.max(np.abs(Ef[mid, j] - Er[mid, j]))) if mid.any() else 0.0
        # floored n below mu (allow 1e-3 for the kinks of min(E, E_mu) on the grid)
        badf = nf[:, j] < mu - 1e-3
        k = int(np.argmin(nf[:, j]))
        rows.append(dict(j=j, hc=float(hc[j]), H=float(Hp[j]), hstar=float(hs[j]), bands=bl, neg=neg,
                         n_stable_below=int(stable.sum()), n_mid=int(mid.sum()),
                         n_mid_touched=int((mid & changed).sum()), dE_mid=dEmid,
                         nf_min_mid_or_band=float(nf[hg[:, j] < hs[j], j].min()) if hs[j] > 0 else np.nan, n_touched_stable=int(touched_stable.sum()),
                         touched_range=(bands(hg[:, j], touched_stable)),
                         nf_min=float(nf[k, j]), h_nf_min=float(hg[k, j]),
                         bad_floored=bands(hg[:, j], badf)))
    return rows, hg, nr, nf, Er, Ef


def static_solver(Q, H_over_hc, B_over_b, L, b=100.0, fit=10.0 / 3.0):
    """A solver of mixed_regime_cases (U_Fr0.5, 1000-m nodes, 20 nodes) with every
    node's discharge, bank height, valley width and reach length below set to one
    section: for evaluating the section's functions, not for a flow solve."""
    import mixed_regime_cases as C
    s, x = C.solver(C.CASES["U_Fr0.5"], 1000.0)
    s._friction_fit = fit
    n = s._n
    s.b = np.full(n, float(b))
    hc = (Q / b) ** (2.0 / 3.0) / s.g ** (1.0 / 3.0)
    s._Qn, s._Bn, s._Ldown = np.full(n, float(Q)), np.full(n, B_over_b * b), np.full(n, float(L))
    s.z_f = s.z_t + H_over_hc * hc
    s._floor_key = None
    return s, hc
