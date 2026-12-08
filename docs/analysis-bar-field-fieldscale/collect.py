"""Collect the per-run summaries and pooled thread sections across the matrix.
Run: /home/awickert/anaconda3/bin/python -I collect.py > collect.out
Reads derived/*_summary.json and derived/*_threads.csv (from analyze_field.py); skips test_* runs.

PRINTS
1. One row per run: configuration, stage measures, stress ratio, thread medians, margin balance
   (margin frame, threshold-bounded margins): F/q = sum of the net inward flux at the margin lines over
   the sum of q there (> 0: margins cut, threads widen; < 0: margins accrete, threads narrow);
   A/q (advection by flow crossing the margin), G/q (gravity on the stress-driven load), D/q (diffusion);
   share of margins with F > 0; Exner adjustment length l_E / L = mean(q) / mean|div q| / L.
2. POOLED thread margins: F/q in bins of the thread's b_perp / h_mean, mean theta / theta_c, thalweg
   theta / theta_c, and h_max / h_t, for the case G = r / sqrt(theta), l_d = lambda G (and G = 0.25).
   A margin row = one threshold-bounded side of one thread section.
"""
import csv
import glob
import json
import os

import numpy as np

H_T = 0.882
print(__doc__)
S = []
for f in sorted(glob.glob("derived/*_summary.json")):
    s = json.load(open(f))
    if s["tag"].startswith("test"):
        continue
    S.append(s)
print("%-14s %5s %2s %4s %4s %5s %4s | %6s %6s %6s | %5s %5s | %5s %5s %5s %5s %5s %5s | %6s %6s %6s %6s %5s %5s | %6s" % (
    "run", "Q", "m", "L", "H/ht", "Sm", "dx", "hbar/H", "bt_tr", "tr", "rWet", "rTr", "thr/s", "b_p", "h_m", "b/h", "thM", "thT",
    "F/q", "A/q", "G/q", "D/q", "F>0", "phim", "lE/L"))
for s in S:
    mg = s.get("margin_Gr_ld", {})
    print("%-14s %5.0f %2d %4.0f %4.1f %5.2f %4.1f | %6.3f %6.3f %6.3f | %5.2f %5.2f | %5.2f %5.1f %5.2f %5.0f %5.2f %5.2f | %6.3f %6.3f %6.4f %6.4f %5.2f %5.1f | %6.3f" % (
        s["tag"], s["Q"], s["m"], s["L"], s["Hr"], s["Sm"], s["dx"], s["bartop_h_over_H"], s["bartop_tr"], s["tr_share"],
        s["ratio_wet_med"], s["ratio_tr_med"] or np.nan, s.get("threads_per_section", np.nan), s.get("b_perp_med", np.nan),
        s.get("h_mean_med", np.nan), s.get("bh_med", np.nan), s.get("th_mean_med", np.nan), s.get("th_thalweg_med", np.nan),
        mg.get("F_q", np.nan), mg.get("A_q", np.nan), mg.get("G_q", np.nan), mg.get("D_q", np.nan), mg.get("share_F_pos", np.nan),
        mg.get("phim_med", np.nan), s["lE_over_L"]["Gr_ld"]))
print("columns: hbar/H median depth on construction bar tops over bar relief; bt_tr share of bar tops transporting;"
      " tr share of window transporting; rWet, rTr median tau/(rho g h S_V) on wet and on transporting cells; thr/s threads per section;"
      " b_p, h_m, b/h medians of b_perp [m], h_mean [m], b_perp/h_mean; thM, thT medians of section-mean and thalweg theta/theta_c;"
      " margin terms for G = r/sqrt(theta), l_d = lambda G; phim median flow angle into the thread at the margin line [deg].")
print("\nSame margin balance with G = 0.25 (l_d = lambda G) and with the helical correction:")
for s in S:
    a_, b_ = s.get("margin_G0.25_ld", {}), s.get("margin_G0.25_ld_hel", {})
    print("  %-14s G0.25: F/q %.3f A/q %.3f G/q %.4f D/q %.5f F>0 %.2f | helical: F/q %.3f A/q %.3f F>0 %.2f" % (
        s["tag"], a_.get("F_q", np.nan), a_.get("A_q", np.nan), a_.get("G_q", np.nan), a_.get("D_q", np.nan), a_.get("share_F_pos", np.nan),
        b_.get("F_q", np.nan), b_.get("A_q", np.nan), b_.get("share_F_pos", np.nan)))

# pooled margins: BAR-FIELD runs only; mesh_* (shorter window) and the thread bed (th_*) excluded, and m1_Q100
# excluded because it is a mirror copy of base_Q200 (identical numbers).
POOL = [s for s in S if not (s["tag"].startswith("th_") or s["tag"].startswith("mesh_") or s["tag"] == "m1_Q100")]
rows = []
for s in POOL:
    fn = "derived/%s_threads.csv" % s["tag"]
    if not os.path.exists(fn):
        continue
    for r in csv.DictReader(open(fn)):
        for side in ("L", "R"):
            if r["edge_" + side] != "thr":
                continue
            rows.append(dict(tag=s["tag"], Q=s["Q"], bh=float(r["b_perp"]) / float(r["h_mean"]), thM=float(r["th_mean"]),
                             thT=float(r["th_thalweg"]), hmx=float(r["h_max"]) / H_T, b=float(r["b_perp"]),
                             q=float(r["q_" + side]), F=float(r["Fm_%s_Gr_ld" % side]), A=float(r["Am_%s_Gr_ld" % side]),
                             G=float(r["Gm_%s_Gr_ld" % side]), F25=float(r["Fm_%s_G0.25_ld" % side]),
                             E=float(r["E_%s_Gr_ld" % side]), phim=float(r["phim_%s_Gr_ld" % side])))
print("\nPOOLED threshold-bounded margins (bar field; see POOL): %d rows from %d runs" % (len(rows), len(POOL)))
V = {k: np.array([r[k] for r in rows]) for k in rows[0]} if rows else {}


def binned(key, edges, label):
    print("\n  F/q against %s (G = r/sqrt(theta)); n, sum F / sum q, A/q, G/q, share F > 0, median phim [deg], share E_strip < 0, F/q with G = 0.25" % label)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (V[key] >= lo) & (V[key] < hi)
        if m.sum() < 20:
            continue
        qs = V["q"][m].sum()
        r = (lo, hi, m.sum(), V["F"][m].sum() / qs, V["A"][m].sum() / qs, V["G"][m].sum() / qs, np.mean(V["F"][m] > 0),
             np.median(V["phim"][m]), np.mean(V["E"][m] < 0), V["F25"][m].sum() / qs)
        out.append(r)
        print("    %7.3g to %7.3g: n %5d  F/q %+.3f  A/q %+.3f  G/q %+.4f  F>0 %.2f  phim %+.1f  E<0 %.2f  F/q(G0.25) %+.3f" % r)
    return out


if rows:
    res = {}
    res["bh"] = binned("bh", [0, 20, 40, 60, 80, 100, 150, 250, 1e9], "b_perp / h_mean")
    res["thM"] = binned("thM", [1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 2.0, 3.0, 99], "section-mean theta / theta_c")
    res["thT"] = binned("thT", [0, 1.0, 1.1, 1.2, 1.4, 1.6, 2.0, 3.0, 99], "thalweg theta / theta_c")
    res["hmx"] = binned("hmx", [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 99], "h_max / h_t")
    np.savez("derived/pooled_margins.npz", **V)

    # THREAD level: sections with BOTH sides bounded by threshold lines. Widening index
    # Wi = (F_L + F_R) / (q_L + q_R) (> 0: both margins cut on balance: the thread widens; < 0: it narrows);
    # migration index Mi = |F_L - F_R| / (q_L + q_R) (one margin cut while the other accretes: the thread shifts).
    T = []
    for s in POOL:
        fn = "derived/%s_threads.csv" % s["tag"]
        if not os.path.exists(fn):
            continue
        for r in csv.DictReader(open(fn)):
            if r["edge_L"] != "thr" or r["edge_R"] != "thr":
                continue
            qL, qR = float(r["q_L"]), float(r["q_R"])
            FL, FR = float(r["Fm_L_Gr_ld"]), float(r["Fm_R_Gr_ld"])
            T.append(dict(tag=s["tag"], bh=float(r["b_perp"]) / float(r["h_mean"]), thM=float(r["th_mean"]),
                          thT=float(r["th_thalweg"]), hmx=float(r["h_max"]) / H_T, qsum=qL + qR, Fsum=FL + FR, Fdif=abs(FL - FR),
                          b=float(r["b_perp"]), Qth=float(r["Q_th"]), dthds=float(r.get("dthds", "nan"))))
    TV = {k: np.array([t[k] for t in T]) for k in T[0]} if T else {}
    print("\nTHREAD LEVEL (both sides threshold-bounded): %d thread sections" % len(T))
    if T:
        print("  all: widening index sum(F_L+F_R)/sum(q_L+q_R) = %+.3f; migration index sum|F_L-F_R|/sum(q) = %.3f; share widening %.3f" % (
            TV["Fsum"].sum() / TV["qsum"].sum(), TV["Fdif"].sum() / TV["qsum"].sum(), np.mean(TV["Fsum"] > 0)))
        for key, edges, lab in (("bh", [0, 20, 40, 60, 80, 100, 150, 1e9], "b_perp / h_mean"),
                                ("thM", [1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 2.0, 99], "section-mean theta/theta_c"),
                                ("hmx", [0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 99], "h_max / h_t")):
            print("  against %s: bin, n, widening index, migration index, share widening" % lab)
            for lo, hi in zip(edges[:-1], edges[1:]):
                m = (TV[key] >= lo) & (TV[key] < hi)
                if m.sum() < 15:
                    continue
                print("    %6.3g to %6.3g: n %4d  Wi %+.3f  Mi %.3f  widening %.2f" % (
                    lo, hi, m.sum(), TV["Fsum"][m].sum() / TV["qsum"][m].sum(), TV["Fdif"][m].sum() / TV["qsum"][m].sum(),
                    np.mean(TV["Fsum"][m] > 0)))
        print("  per run: n, Wi, Mi")
        for s in POOL:
            m = TV["tag"] == s["tag"]
            if m.sum():
                print("    %-14s %4d  %+.3f  %.3f" % (s["tag"], m.sum(), TV["Fsum"][m].sum() / TV["qsum"][m].sum(), TV["Fdif"][m].sum() / TV["qsum"][m].sum()))
        if np.isfinite(TV["dthds"]).any():
            print("  against the along-stream change of theta/theta_c (dthds [1/m]; > 0 accelerating): bin, n, Wi, share widening")
            for lo, hi in ((-1, -0.01), (-0.01, -0.003), (-0.003, -0.001), (-0.001, 0.001), (0.001, 0.003), (0.003, 0.01), (0.01, 1)):
                m = (TV["dthds"] >= lo) & (TV["dthds"] < hi)
                if m.sum() >= 15:
                    print("    %+7.3f to %+7.3f: n %4d  Wi %+.3f  widening %.2f  median theta/theta_c %.2f" % (
                        lo, hi, m.sum(), TV["Fsum"][m].sum() / TV["qsum"][m].sum(), np.mean(TV["Fsum"][m] > 0), np.median(TV["thM"][m])))
            ok = np.isfinite(TV["dthds"])
            print("  correlation over sections: corr(sign of Wi section, dthds) = %.3f; corr(thM, dthds) = %.3f" % (
                np.corrcoef(TV["Fsum"][ok] / TV["qsum"][ok], TV["dthds"][ok])[0, 1], np.corrcoef(TV["thM"][ok], TV["dthds"][ok])[0, 1]))
        print("  per run, split at section-mean theta/theta_c = 1.15 (PROPOSED split): n, Wi below | n, Wi above")
        for s in POOL:
            m = TV["tag"] == s["tag"]
            lo_, hi_ = m & (TV["thM"] < 1.15), m & (TV["thM"] >= 1.15)
            f = lambda mm: TV["Fsum"][mm].sum() / TV["qsum"][mm].sum() if mm.sum() else np.nan
            print("    %-14s %4d %+.3f | %4d %+.3f" % (s["tag"], lo_.sum(), f(lo_), hi_.sum(), f(hi_)))
        np.savez("derived/pooled_threads.npz", **{k: v for k, v in TV.items() if k != "tag"}, tag=TV["tag"].astype(str))
    # per run stage series
    print("\nThe base stage series (m 2, L 400, H/h_t 1, Sm 0.04):")
    for s in sorted([s for s in S if s["tag"].startswith("base_")], key=lambda s: s["Q"]):
        print("  Q %5.0f: bar-top depth / H %.3f, bar tops transporting %.3f, window transporting %.3f, F/q %.3f" % (
            s["Q"], s["bartop_h_over_H"], s["bartop_tr"], s["tr_share"], s.get("margin_Gr_ld", {}).get("F_q", np.nan)))
