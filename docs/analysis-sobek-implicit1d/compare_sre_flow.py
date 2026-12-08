"""Water-surface profiles over a fixed bed: D-Flow FM with FlowSolver = implicit1d (SRE)
against D-Flow FM's default solver, FluvTree, and continuous reference integrations.

Inputs:
  <run>.json in this directory (sre_flow.py), the implicit1d runs; the run names are given
      on the command line (default: the srep_<case>+dhtyp0cfl10 and +dhtyp0cfl100 runs).
      The implicit1d solution never meets its own convergence criteria here (REPORT.md Q1),
      and the level wanders from step to step, so the SRE profile used is the MEAN over the
      last NLAST maps, and its spread is reported: band = max over nodes of
      (max - min over those maps).
  ../analysis-delft-benchmark/delft_<case>.json   default D-Flow FM solver, nodes every 100 m,
      last map of 30 days (the flow benchmark's stored result)
  sre_fm_pernode_<case>.json (if present)        default solver on the per-node geometry used
      for implicit1d (sre_flow.py), a control of that input change
  ../analysis-delft-benchmark/case_<case>_m<m>.json  FluvTree, divided channel with Coriolis
      alpha, cells of 2 km (m = 1) and 500 m (m = 4)
  continuous references (backwater_overbank only), from ../analysis-delft-overbank/independent_gvf.py
      (imported read-only; no FluvTree or D-Flow FM code): EA = energy equation with alpha, sharp
      bank (FluvTree converged); M1 = momentum (= energy) with coefficient 1 on D-Flow FM's bank
      step eps = 0.001 m; MB = momentum with the Boussinesq beta on eps = 0.001 m (beta =
      A sum(K_i^2 / A_i) / K^2, the same expression as SRE's alpha_B, FLBOCH.f90:764-776).
Comparison method, as ../analysis-delft-benchmark/compare.py: at FluvTree's cell centers
(x = 0 to 200 km; 101 points for 2-km cells, 404 for 500-m cells; the D-Flow FM profiles are
interpolated linearly in x to them); D-Flow FM against D-Flow FM and against the continuous
references at the D-Flow FM nodes with x <= 200 km (2001 nodes), as ../analysis-delft-overbank/
compare_variants.py.
Columns:
  case   : flow case (normal 0, drawdown -1.5 m, backwater_overbank +3.0 m at base level)
  A - B  : profiles differenced. S = implicit1d (mean of last NLAST maps), D = default D-Flow FM
           (benchmark), Dp = default D-Flow FM on the per-node geometry, FT = FluvTree
           (2 km) or (500 m), EA, M1, MB as above
  n      : number of comparison points
  max|d| : largest |A - B| [m];  at x [km];  d(181.5): signed A - B at x = 181.5 km [m] (linear
           interpolation); med|d| : median |A - B| [m]
Run: python compare_sre_flow.py [run ...]
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "analysis-delft-benchmark")
OVB = os.path.join(HERE, "..", "analysis-delft-overbank")
NLAST = 20
L = lambda f: json.load(open(f))


def row(case, lab, x, a, b, xmax=None):
    m = np.ones_like(x, bool) if xmax is None else x <= xmax
    d = a - b
    i = np.argmax(np.abs(d[m]))
    print(f"{case:>18} {lab:>26} {m.sum():5d} {np.abs(d[m]).max():8.4f} {x[m][i] / 1000:7.2f} "
          f"{np.interp(181500.0, x, d):9.4f} {np.median(np.abs(d[m])):8.4f}")


if __name__ == "__main__":
    print(__doc__)
    runs = sys.argv[1:] or [f"srep_{c}+{o}" for o in ("dhtyp0cfl10", "dhtyp0cfl100")
                            for c in ("normal_flow", "drawdown", "backwater_overbank")]
    print(f"NLAST = {NLAST}")
    print(f"{'case':>18} {'A - B':>26} {'n':>5} {'max|d|':>8} {'at x':>7} {'d(181.5)':>9} {'med|d|':>8}")
    refs = None
    for run in runs:
        o = L(os.path.join(HERE, f"{run}.json"))
        case = o["case"]
        x = np.array(o["x"])
        W = np.array(o["water_all"])[-NLAST:]
        s = W.mean(axis=0)
        band = (W.max(axis=0) - W.min(axis=0))
        print(f"-- {run}: {len(o['t'])} maps, last t = {o['t'][-1]:.0f} s; band over the last {NLAST} maps: "
              f"max {band.max():.4f} m at {x[band.argmax()] / 1000:.1f} km, median {np.median(band):.4f} m")
        D = L(os.path.join(BENCH, f"delft_{case}.json"))
        assert np.allclose(D["x"], x)
        row(case, "S - D", x, s, np.array(D["water"]), 200000.0)
        f = os.path.join(HERE, f"sre_fm_pernode_{case}.json")
        if os.path.exists(f):
            P = L(f)
            row(case, "Dp - D (control)", x, np.array(P["water"]), np.array(D["water"]), 200000.0)
        for m, tag in ((1, "2 km"), (4, "500 m")):
            F = L(os.path.join(BENCH, f"case_{case}_m{m}.json"))
            xf = np.array(F["x"])
            row(case, f"S - FT ({tag})", xf, np.interp(xf, x, s), np.array(F["water"]))
            row(case, f"D - FT ({tag})", xf, np.interp(xf, x, np.array(D["water"])), np.array(F["water"]))
        if case == "backwater_overbank":
            if refs is None:
                sys.path.insert(0, OVB)
                import independent_gvf as gv                       # noqa: E402 (read-only use)
                xo = np.arange(0.0, gv.x_bl + 1.0, 25.0)
                refs = {"EA": gv.integrate("energy", "alpha", 0.0, x_out=xo),
                        "M1": gv.integrate("momentum", "one", 1e-3, x_out=xo),
                        "MB": gv.integrate("momentum", "beta", 1e-3, x_out=xo)}
                json.dump({k: dict(x=v[0].tolist(), water=v[1].tolist()) for k, v in refs.items()},
                          open(os.path.join(HERE, "reference_profiles.json"), "w"))
            for k, (xr, zr) in refs.items():
                row(case, f"S - {k}", x, s, np.interp(x, xr, zr), 200000.0)
                row(case, f"D - {k}", x, np.array(D["water"]), np.interp(x, xr, zr), 200000.0)
            row(case, "MB - M1", x, np.interp(x, *refs["MB"]), np.interp(x, *refs["M1"]), 200000.0)
            row(case, "MB - EA", x, np.interp(x, *refs["MB"]), np.interp(x, *refs["EA"]), 200000.0)
