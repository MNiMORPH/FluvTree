"""Bed-change cases: D-Flow FM morphology on FlowSolver = implicit1d (S) against FluvTree (FT)
and against D-Flow FM morphology on the default solver (D), by the method of
../analysis-bedchange-benchmark/compare_bedchange.py (its functions `at`, `front` and
`delft_balance` are copied here verbatim, since importing that script would run it).

Inputs:
  bed_<case>_dx<DX>_spy<n>[_tag].json   this directory (sre_bedchange.py): implicit1d, nodes every
                                        DX m, n bed steps per year (MorFac 1)
  ../analysis-bedchange-benchmark/fluvtree_<case>_dx<500|2000>.json   FluvTree
  ../analysis-bedchange-benchmark/delft_<case>_mf100_dx200_y50.json   the benchmark's D-Flow FM baseline
                                        (default solver, MorFac 100, 200-m nodes, 50 yr)
Run: python compare_sre_bedchange.py
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BCB = os.path.join(HERE, "..", "analysis-bedchange-benchmark")
TIMES = [1.0, 5.0, 20.0, 50.0]
L = lambda f: json.load(open(f))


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


def table1_row(case, T, na, A, nb, Bm):
    ia, ib, ia0, ib0 = at(A, T), at(Bm, T), at(A, 0.0), at(Bm, 0.0)
    if None in (ia, ib, ia0, ib0):
        return
    xa, xb = np.array(A["x"]), np.array(Bm["x"])
    keep = (xb >= xa[0]) & (xb <= xa[-1])
    za = np.interp(xb[keep], xa, np.array(A["bed"][ia]))
    zb = np.array(Bm["bed"][ib])[keep]
    d = np.abs(za - zb)
    dza = np.max(np.array(A["bed"][ia]) - np.array(A["bed"][ia0]))
    dzb = np.max(np.array(Bm["bed"][ib]) - np.array(Bm["bed"][ib0]))
    print(f"{case:>6} {T:6g} {na + ' vs ' + nb:>40} {keep.sum():5d} {d.max():9.4f} {np.median(d):9.4f} "
          f"{xb[keep][d.argmax()] / 1000:7.1f} {dza:9.4f} {dzb:9.4f}")


if __name__ == "__main__":
    print(__doc__)
    print("Columns, table 1 (bed elevation, model A against model B), as compare_bedchange.py:")
    print("  A vs B      : S <run> = implicit1d (spy = bed steps per yr); D mf100_dx200_y50 = default-solver baseline;")
    print("                FT dx<cell> = FluvTree")
    print("  n           : comparison points: the nodes of B inside both domains (A interpolated linearly in x)")
    print("  max|dz|, med|dz| [m]: largest and median absolute bed difference; at x [km]: where the largest is")
    print("  max dz_A, dz_B [m]  : largest bed change since t = 0 in each model")
    print()
    print(f"{'case':>6} {'t':>6} {'A vs B':>40} {'n':>5} {'max|dz|':>9} {'med|dz|':>9} {'at x':>7} {'max dz_A':>9} {'max dz_B':>9}")
    S = {}
    for f in sorted(os.listdir(HERE)):
        if f.startswith("bed_case") and f.endswith(".json") and "smoke" not in f:
            S[f[4:-5]] = L(os.path.join(HERE, f))
    for case in ("case0", "caseA", "caseB"):
        ft = {k: L(os.path.join(BCB, f"fluvtree_{case}_dx{k}.json")) for k in (500, 2000)}
        D = L(os.path.join(BCB, f"delft_{case}_mf100_dx200_y50.json"))
        base = S.get(f"{case}_dx200_spy400")
        for T in TIMES:
            if base is not None:
                table1_row(case, T, "S dx200_spy400", base, "FT dx500", ft[500])
                table1_row(case, T, "S dx200_spy400", base, "FT dx2000", ft[2000])
                table1_row(case, T, "S dx200_spy400", base, "D mf100_dx200_y50", D)
            table1_row(case, T, "D mf100_dx200_y50", D, "FT dx500", ft[500])
            for k, R in S.items():                       # sensitivity runs against their own reference
                if k.startswith(case) and k.endswith(("_y5", "_y5it300")) and k != f"{case}_dx200_spy400_y5":
                    ref = S.get(f"{case}_dx200_spy400_y5")
                    if ref is not None:
                        table1_row(case, T, "S " + k[len(case) + 1:], R, "S dx200_spy400_y5", ref)
        print()
    print("Columns, table 2 (mass balance of each model on its own, solid volumes [m3]), as compare_bedchange.py:")
    print("  stored: FluvTree, the solver's stored_volume; D-Flow FM (S and D), (1 - lambda_p) b sum(dz x cell length)")
    print("          to the last internal edge; supplied: FluvTree head flux integrated; D-Flow FM rate x time;")
    print("  out: FluvTree outlet flux integrated; D-Flow FM b x mesh1d_sbn on the last internal edge, trapezoid over")
    print("       the yearly maps; residual = stored - (supplied - out); rel. = residual / supplied;")
    print("  front [km]: half-height crossing on the thinning side; centroid [km]: x of the deposit's center of mass")
    print()
    print(f"{'case':>6} {'t':>6} {'model':>20} {'stored':>14} {'supplied':>14} {'out':>14} {'residual':>12} {'rel.':>9} {'front':>8} {'centroid':>9}")
    for case in ("case0", "caseA", "caseB"):
        models = [("FT dx500", L(os.path.join(BCB, f"fluvtree_{case}_dx500.json")), "ft"),
                  ("D mf100_dx200_y50", L(os.path.join(BCB, f"delft_{case}_mf100_dx200_y50.json")), "d")]
        if f"{case}_dx200_spy400" in S:
            models.append(("S dx200_spy400", S[f"{case}_dx200_spy400"], "d"))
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
                print(f"{case:>6} {T:6g} {name:>20} {stored:14.6e} {supplied:14.6e} {out:14.6e} {res:12.4e} "
                      f"{res / supplied:9.2e} {front(x, dz) / 1000:8.2f} {cen / 1000:9.2f}")
        print()
    print("Table 3: stored solid volume relative to FluvTree 500 m, (V_model / V_FT - 1) [%], volumes as in table 2")
    for case in ("caseA", "caseB"):
        F = L(os.path.join(BCB, f"fluvtree_{case}_dx500.json"))
        D = L(os.path.join(BCB, f"delft_{case}_mf100_dx200_y50.json"))
        Sm = S.get(f"{case}_dx200_spy400")
        for T in TIMES:
            vf = F["stored_volume"][at(F, T)]
            vd = delft_balance(D, at(D, T), at(D, 0.0))[0]
            vs = delft_balance(Sm, at(Sm, T), at(Sm, 0.0))[0] if Sm is not None else np.nan
            print(f"{case:>6} {T:6g}   D mf100_dx200_y50 {100 * (vd / vf - 1):7.2f} %   S dx200_spy400 {100 * (vs / vf - 1):7.2f} %")
