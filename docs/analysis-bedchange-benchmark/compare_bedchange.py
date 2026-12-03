"""Bed-change benchmark, fixed width, no floodplain: D-Flow FM 1D against FluvTree.

Inputs (this directory): fluvtree_<case>_dx<DX>.json (fluvtree_bedchange.py) and
delft_<case>_mf<M>_dx<DX>.json (delft_bedchange.py).
Run: python compare_bedchange.py
"""
import glob, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TIMES = [1.0, 5.0, 20.0, 50.0, 200.0]
L = lambda f: json.load(open(os.path.join(HERE, f)))


def at(d, T):
    """Index of morphological time T [yr] in a result (None if absent)."""
    t = np.array(d["times_yr"])
    i = np.nonzero(np.abs(t - T) < 1e-6)[0]
    return int(i[-1]) if len(i) else None


def front(x, dz):
    """Deposit front: where the bed change crosses half of its largest value, on the
    side where the deposit thins out (the upstream crossing if the largest change
    lies downstream of the middle of the reach, else the downstream crossing).
    Linear interpolation between nodes; nan if there is no deposit."""
    m = np.max(dz)
    if not m > 0:
        return np.nan
    half = 0.5 * m
    k = int(np.argmax(dz))
    if x[k] > 0.5 * (x[0] + x[-1]):            # deposit at the outlet: front upstream
        for j in range(k, 0, -1):
            if dz[j - 1] < half <= dz[j]:
                return x[j - 1] + (half - dz[j - 1]) / (dz[j] - dz[j - 1]) * (x[j] - x[j - 1])
        return x[0]
    for j in range(k, len(x) - 1):             # deposit at the head: front downstream
        if dz[j + 1] < half <= dz[j]:
            return x[j] + (dz[j] - half) / (dz[j] - dz[j + 1]) * (x[j + 1] - x[j])
    return x[-1]


def delft_balance(d, i, i0):
    """Solid volumes for D-Flow FM over the control volume from the upstream boundary
    to the last internal edge (x = 201.95 km at 100 m nodes): stored = (1 - lambda_p)
    b sum(dz l) over nodes 0..N-2 (half cell at node 0); supplied = prescribed rate x
    time; out = b x the transport on the last internal edge (mesh1d_sbn, map output),
    integrated over the yearly maps by the trapezoid rule."""
    x = np.array(d["x"]); bed = np.array(d["bed"]); b, lam = d["b"], d["lambda_p"]
    dx = x[1] - x[0]
    ell = np.full(len(x), dx); ell[0] = 0.5 * dx
    dz = bed[i] - bed[i0]
    stored = (1 - lam) * b * np.sum(dz[:-1] * ell[:-1])
    T = d["times_yr"][i] * d["year_s"] if "year_s" in d else d["times_yr"][i] * 365.25 * 86400
    supplied = d["supply"] * T
    out = np.nan
    if d.get("sb_out") is not None:
        t = np.array(d["times_yr"][i0:i + 1]) * 365.25 * 86400
        q = np.array(d["sb_out"][i0:i + 1]) * b
        out = float(np.sum(0.5 * (q[1:] + q[:-1]) * np.diff(t)))
    return stored, supplied, out


print(__doc__)
print("Columns, table 1 (bed elevation, model A against model B):")
print("  case, t [yr]   : case and morphological time")
print("  A vs B         : D = D-Flow FM (mf = MorFac, dx = node spacing [m]); FT = FluvTree (dx = cell size [m])")
print("  n              : comparison points: the nodes of B inside both domains (A interpolated linearly in x)")
print("  max|dz| [m]    : largest absolute difference in bed elevation over the points")
print("  med|dz| [m]    : median absolute difference in bed elevation")
print("  at x [km]      : position of the largest difference")
print("  max dz_A, dz_B : largest bed change since t = 0 in each model [m]")
print()
fts = {os.path.basename(f)[9:-5]: L(os.path.basename(f)) for f in sorted(glob.glob(os.path.join(HERE, "fluvtree_case*_dx*.json")))}
dfs = {os.path.basename(f)[6:-5]: L(os.path.basename(f)) for f in sorted(glob.glob(os.path.join(HERE, "delft_case*_mf*_dx*.json")))}
print(f"{'case':>6} {'t':>6} {'A vs B':>34} {'n':>5} {'max|dz|':>9} {'med|dz|':>9} {'at x':>7} {'max dz_A':>9} {'max dz_B':>9}")
rows = []
for case in ("case0", "caseA", "caseB"):
    pairs = []
    for dk, D in dfs.items():
        if dk.startswith(case + "_"):
            for fk, F in fts.items():
                if fk.startswith(case + "_"):
                    pairs.append((f"D {dk[len(case) + 1:]}", D, f"FT {fk[len(case) + 1:]}", F, "delft"))
    base = dfs.get(f"{case}_mf100_dx200_y50")
    for dk, D in dfs.items():
        if dk.startswith(case + "_") and base is not None and D is not base:
            pairs.append((f"D {dk[len(case) + 1:]}", D, "D mf100_dx200_y50", base, "delft-delft"))
    fa, fb = fts.get(f"{case}_dx500"), fts.get(f"{case}_dx2000")
    if fa is not None and fb is not None:
        pairs.append(("FT dx500", fa, "FT dx2000", fb, "ft-ft"))
    for T in TIMES:
        for na, A, nb, Bm, kind in pairs:
            ia, ib = at(A, T), at(Bm, T)
            ia0 = at(A, 0.0); ib0 = at(Bm, 0.0)
            if None in (ia, ib, ia0, ib0):
                continue
            xa, xb = np.array(A["x"]), np.array(Bm["x"])
            keep = (xb >= xa[0]) & (xb <= xa[-1])
            za = np.interp(xb[keep], xa, np.array(A["bed"][ia]))
            zb = np.array(Bm["bed"][ib])[keep]
            d = np.abs(za - zb)
            dza = np.max(np.array(A["bed"][ia]) - np.array(A["bed"][ia0]))
            dzb = np.max(np.array(Bm["bed"][ib]) - np.array(Bm["bed"][ib0]))
            print(f"{case:>6} {T:6g} {na + ' vs ' + nb:>34} {keep.sum():5d} {d.max():9.4f} {np.median(d):9.4f} "
                  f"{xb[keep][d.argmax()] / 1000:7.1f} {dza:9.4f} {dzb:9.4f}")
    print()

print("Columns, table 2 (mass balance of each model on its own, solid volumes [m3]):")
print("  model          : as above")
print("  stored         : change in stored sediment: FluvTree, the solver's stored_volume; D-Flow FM, (1 - lambda_p) b")
print("                   sum(dz x cell length) from the upstream boundary to the last internal edge")
print("  supplied       : FluvTree, head flux integrated over the steps (trapezoid); D-Flow FM, prescribed rate x time")
print("  out            : FluvTree, outlet flux integrated over the steps (trapezoid); D-Flow FM, b x mesh1d_sbn on the")
print("                   last internal edge, integrated over the yearly maps (trapezoid)")
print("  residual       : stored - (supplied - out); relative: residual / supplied")
print("  front [km]     : deposit front, where the bed change crosses half its largest value on the thinning side")
print("                   (definition is a proposal); centroid [km]: x of the deposit's center of mass")
print()
print(f"{'case':>6} {'t':>6} {'model':>16} {'stored':>14} {'supplied':>14} {'out':>14} {'residual':>12} {'rel.':>9} {'front':>8} {'centroid':>9}")
for case in ("case0", "caseA", "caseB"):
    models = [(f"FT {k[len(case) + 1:]}", v, "ft") for k, v in fts.items() if k.startswith(case + "_")] + \
             [(f"D {k[len(case) + 1:]}", v, "d") for k, v in dfs.items() if k.startswith(case + "_")]
    for T in TIMES:
        for name, M, kind in models:
            i, i0 = at(M, T), at(M, 0.0)
            if i is None or i0 is None:
                continue
            x = np.array(M["x"]); dz = np.array(M["bed"][i]) - np.array(M["bed"][i0])
            if kind == "ft":
                stored, supplied, out = M["stored_volume"][i], M["supplied"][i], M["passed_out"][i]
            else:
                stored, supplied, out = delft_balance(M, i, i0)
            res = stored - (supplied - out)
            cen = np.sum(x * dz) / np.sum(dz) if np.sum(dz) != 0 else np.nan
            print(f"{case:>6} {T:6g} {name:>16} {stored:14.6e} {supplied:14.6e} {out:14.6e} {res:12.4e} "
                  f"{res / supplied:9.2e} {front(x, dz) / 1000:8.2f} {cen / 1000:9.2f}")
    print()
