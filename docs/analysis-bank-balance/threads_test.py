"""
Thread by thread: net lateral bed-load input to the thalweg against downstream export
(AW, 2026-12-07). Does a minor thread fill faster, relative to what it exports, than
the main thread of the same section?

INPUT: a laser-scan DEM (1 mm pixels, 1 mm vertical resolution; flow STOPPED, so no
water surface). Default: ~/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif, reach
x = 0.45 to 1.50 m, y window 0.80 to 1.70 m (docs/analysis-tofelde-2019/scan_geometry.py),
Q = 95 mL/s (protocol, assumed), S = 0.0704 along the thread (scan_geometry.out).
Second DEM: argument "dem2" (151121_T_IWMC_01 scan 15; Q 126 mL/s from the run log;
reach x = 0.45 to 1.45 m, above the tributary fan; S from this script's long profile,
computed the same way as scan_geometry.py and checked on DEM 1 against 0.0704).

DEFINITIONS (every one PROPOSED unless it is taken from the named script):
- Valley floor of a section: between the wall feet of scan_geometry.py (5-mm running
  median; first cell outward of the thalweg from which z rises >= 10 mm in the next 20 mm).
- Section smoothing for everything below: Gaussian across the section, SIGMA (5, 10, 20 mm;
  cross_stream.py used 10 mm).
- Thread: a local minimum of the smoothed floor with prominence >= PROM (1, 2, 3 mm;
  scan_geometry.py used 2 mm on a 5-mm running median). A floor with no such minimum
  is one thread at its lowest point. Threads are divided at the highest point of the
  floor between neighboring thalwegs (the dividing bar top).
- Water, two ways:
  (a) ONE STAGE: every floor cell below the stage eta is wet; eta carries Q in all.
  (b) CONNECTED (as cross_stream.py): only the wet cells connected to the deepest point.
  Per-cell discharge q = 8.1 (h/k_s)^(1/6) sqrt(g h S) h, k_s = 6.8 D (also 2.5 D).
- theta = h S / (R D) from the local depth; q_x = 3.97 sqrt(R g D^3) (theta - 0.0495)^1.5
  (Wong-Parker as in GRLP); also LMC: 10.6 sqrt(R g D^3) (theta - tc)(sqrt(theta) - sqrt(tc)
  + 0.025), tc = Soulsby-Whitehouse, printed below (Lajeunesse et al. 2010 Eq. 35 as in equilibria.py).
- q_y = - l_d dq_x/dy - G q_x dz/dy, l_d = LAMBDA G, LAMBDA = 0.12 D, G = 0.25 and 0.88.
  Both terms are proportional to G, so every lateral input below scales exactly as G.
- Thread quantities: Q_w (its discharge); h_max = greatest depth; hbar = mean depth over its
  wet cells; W = wet width; theta_mean = hbar S/(R D); theta_thal = h_max S/(R D);
  Q_x = sum of q_x dy over the thread [m3/s of solids].
- Thalweg zone: cells of the thread with h >= F h_max (F = 0.6; also 0.5, 0.75).
  I = net lateral input to it per unit downstream length = sum of (- dq_y/dy) dy over
  the zone [m2/s of solids]. Ratio r = I / Q_x [1/m]; filling length L_fill = Q_x / I [m]
  (defined only where I > 0). Filling time T_fill = A_zone (1 - 0.35) / I, A_zone =
  sum over the zone of (h - F h_max) dy (the area of the section below the level F h_max
  under the stage) [s].
- Main thread: the largest Q_w in the section; the others are minor.
Run: python threads_test.py > threads_test.out ; python threads_test.py dem2 > threads_test_dem2.out
"""
import sys
import numpy as np
import rasterio
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks
from scipy.stats import spearmanr, wilcoxon, binomtest, mannwhitneyu

D, R, g, nu = 144e-6, 1.65, 9.81, 1.0e-6
TC = 0.0495
Dstar = D * (R * g / nu ** 2) ** (1 / 3)
TC_SW = 0.30 / (1 + 1.2 * Dstar) + 0.055 * (1 - np.exp(-0.020 * Dstar))   # as equilibria.py line 42
LAMBDA = 0.12 * D
POR = 0.35
JUMP = 0.02            # m, scan_geometry.py: thalweg shift that counts as another thread
DEFAULT = dict(sigma=0.010, prom=0.002, mode="a", ks=6.8 * D, G=0.25, F=0.6, law="WP")

DEM2 = len(sys.argv) > 1 and sys.argv[1] == "dem2"
if DEM2:
    DEM = "/home/awickert/Dropbox/151121_T_IWMC_01__DEM__0015.tif"
    Q, X0, X1 = 126e-6, 0.45, 1.45
else:
    DEM = "/home/awickert/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif"
    Q, X0, X1 = 95e-6, 0.45, 1.50
Y0, Y1 = 0.80, 1.70

with rasterio.open(DEM) as src:
    z = src.read(1).astype(float)
    tr = src.transform
dxp = tr.a
x = tr.c + dxp * (np.arange(z.shape[1]) + 0.5)
y = tr.f + tr.e * (np.arange(z.shape[0]) + 0.5)
iy = np.sort(np.where((y >= Y0) & (y <= Y1))[0])[::-1]
yy = y[iy]
print(__doc__)
print("INPUT DEM:", DEM)
print("reach x %.2f to %.2f m, y %.2f to %.2f m; Q %.0f mL/s; pixel %.1f mm" % (X0, X1, Y0, Y1, Q * 1e6, dxp * 1e3))
print("D %.0f um, R %.2f, LAMBDA %.3g m, porosity %.2f, WP theta_c %.4f, LMC tc (Soulsby-Whitehouse) %.4f" % (
    D * 1e6, R, LAMBDA, POR, TC, TC_SW))


def wall_feet(zmed, k0):
    """scan_geometry.py's wall-foot rule, unchanged (WALL_SLOPE 0.5, WALL_RUN 20 px)."""
    out = []
    for step in (-1, 1):
        k, n = k0, 20
        while n < k < len(zmed) - 1 - n and (zmed[k + step * n] - zmed[k]) < 0.5 * n * dxp:
            k += step
        out.append(k)
    return out


# ---- long profile, scan_geometry.py's method (checked on DEM 1 against S = 0.0704) ----
cols = np.where((x >= X0) & (x <= X1))[0]
zt, yt = [], []
for j in cols:
    zm = median_filter(z[iy, j], size=5, mode="nearest")
    k0 = int(np.argmin(zm))
    zt.append(zm[k0]); yt.append(yy[k0])
zt, yt, xc = np.array(zt), np.array(yt), x[cols]
St = -np.polyfit(xc, zt, 1)[0]
st = int(round(0.01 / dxp))
dyy = np.diff(yt[::st])
seg = np.hypot(np.diff(xc[::st]), np.where(np.abs(dyy) > JUMP, 0.0, dyy))
sinu = seg.sum() / (xc[::st][-1] - xc[::st][0])
S = St / sinu
print("LONG PROFILE (scan_geometry.py method): S_t = %.4f along x, sinuosity %.3f, S along the thread = %.4f (used)" % (St, sinu, S))


def conv(h, ks):
    return 8.1 * (np.maximum(h, 1e-12) / ks) ** (1 / 6) * np.sqrt(g * h * S) * h


def qx_of(h, law):
    th = h * S / (R * D)
    if law == "WP":
        return 3.97 * np.sqrt(R * g * D ** 3) * np.maximum(th - TC, 0.0) ** 1.5
    return 10.6 * np.sqrt(R * g * D ** 3) * np.maximum(th - TC_SW, 0) * (np.sqrt(np.maximum(th, TC_SW)) - np.sqrt(TC_SW) + 0.025)


def floor_of(j):
    zr = z[iy, j]
    zm = median_filter(zr, size=5, mode="nearest")
    lf, rf = wall_feet(zm, int(np.argmin(zm)))
    return zr, lf, rf


FLOORS = {}


def section(j, p):
    """Threads and their balance at column j under parameter set p. Returns list of thread dicts."""
    if j not in FLOORS:
        FLOORS[j] = floor_of(j)
    zr, lf, rf = FLOORS[j]
    zs = gaussian_filter1d(zr, p["sigma"] / dxp)
    fl = zs[lf:rf + 1]
    if fl.size < 30:
        return None
    pk, _ = find_peaks(-fl, prominence=p["prom"])
    if len(pk) == 0:
        pk = np.array([int(np.argmin(fl))])
    div = [0] + [pk[i] + int(np.argmax(fl[pk[i]:pk[i + 1] + 1])) for i in range(len(pk) - 1)] + [fl.size - 1]
    kdeep = int(np.argmin(fl))
    lo, hi = fl.min(), fl.min() + 0.05

    def wetted(eta):
        h = np.clip(eta - fl, 0, None)
        if p["mode"] == "b":
            wet = h > 0
            l = kdeep
            while l > 0 and wet[l - 1]:
                l -= 1
            r = kdeep
            while r < fl.size - 1 and wet[r + 1]:
                r += 1
            h[:l] = 0; h[r + 1:] = 0
        return h
    for _ in range(60):
        eta = 0.5 * (lo + hi)
        h = wetted(eta)
        lo, hi = (eta, hi) if conv(h, p["ks"]).sum() * dxp < Q else (lo, eta)
    h = wetted(hi)
    q = np.where(h > 0, conv(h, p["ks"]), 0.0)
    qx = qx_of(h, p["law"])
    qy = -LAMBDA * p["G"] * np.gradient(qx, dxp) - p["G"] * qx * np.gradient(fl, dxp)
    net = -np.gradient(qy, dxp)
    out = []
    for i, k in enumerate(pk):
        a, b = div[i], div[i + 1]
        hi_, qi = h[a:b + 1], q[a:b + 1]
        t = dict(x=x[j], y=yy[lf + k], Qw=qi.sum() * dxp, hmax=hi_.max(), ntr=len(pk))
        wet = hi_ > 0
        t["W"] = wet.sum() * dxp
        t["hbar"] = hi_[wet].mean() if wet.any() else 0.0
        t["th_mean"] = t["hbar"] * S / (R * D)
        t["th_thal"] = t["hmax"] * S / (R * D)
        t["Qx"] = qx[a:b + 1].sum() * dxp
        if t["hmax"] > 0:
            zone = hi_ >= p["F"] * t["hmax"]
            t["I"] = net[a:b + 1][zone].sum() * dxp
            t["A"] = (hi_[zone] - p["F"] * t["hmax"]).sum() * dxp
        else:
            t["I"], t["A"] = 0.0, 0.0
        t["r"] = t["I"] / t["Qx"] if t["Qx"] > 0 else np.nan
        t["L"] = t["Qx"] / t["I"] if (t["I"] > 0 and t["Qx"] > 0) else np.nan
        t["T"] = t["A"] * (1 - POR) / t["I"] if (t["I"] > 0 and t["A"] > 0) else np.nan
        out.append(t)
    act = [t for t in out if t["Qw"] > 0]
    if act:
        main = max(act, key=lambda t: t["Qw"])
        for t in out:
            t["share"] = t["Qw"] / Q
            t["main"] = t is main
            t["active"] = t["Qw"] > 0 and t["Qx"] > 0
        main["deepest"] = True
    return out


def run(p, dx=0.02):
    js = np.where((x >= X0) & (x <= X1))[0][::int(round(dx / dxp))]
    secs = []
    for j in js:
        s = section(j, p)
        if s:
            secs.append(s)
    return secs


def compare(secs):
    """Paired main-minor comparison within sections with >= 2 active threads."""
    pairs, allt = [], []
    for s in secs:
        act = [t for t in s if t.get("active")]
        allt += act
        if len(act) < 2:
            continue
        m = [t for t in act if t["main"]]
        if not m:
            continue
        m = m[0]
        for t in act:
            if t is not m:
                pairs.append((m, t))
    return pairs, allt


def summary(secs, label, verbose=False):
    pairs, allt = compare(secs)
    nsec = sum(1 for s in secs if sum(t.get("active", False) for t in s) >= 2)
    n = len(pairs)
    if n == 0:
        return "%-40s sections %3d  multi %3d  threads %3d  pairs   0" % (label, len(secs), nsec, len(allt))
    rm = np.array([m["r"] for m, t in pairs]); rn = np.array([t["r"] for m, t in pairs])
    k = int(np.sum(rn > rm))
    pb = binomtest(k, n).pvalue
    pw = wilcoxon(rn - rm).pvalue if n >= 6 and np.any(rn != rm) else np.nan
    Lm = np.array([m["L"] for m, t in pairs]); Ln = np.array([t["L"] for m, t in pairs])
    ok = np.isfinite(Lm) & np.isfinite(Ln)
    Tm = np.array([m["T"] for m, t in pairs]); Tn = np.array([t["T"] for m, t in pairs])
    okT = np.isfinite(Tm) & np.isfinite(Tn)
    # chains: the same pair of threads in consecutive 2-cm sections (both thalwegs within JUMP) is one chain
    chains = []
    for (m, t), d in zip(pairs, rn - rm):
        for c in chains:
            pm, pt = c[-1][0]
            if 0 < m["x"] - pm["x"] <= 0.021 and abs(m["y"] - pm["y"]) <= JUMP and abs(t["y"] - pt["y"]) <= JUMP:
                c.append(((m, t), d)); break
        else:
            chains.append([((m, t), d)])
    cd = np.array([np.median([d for _, d in c]) for c in chains])
    kc = int(np.sum(cd > 0))
    pc = binomtest(kc, len(cd)).pvalue
    return ("%-40s sections %3d  multi %3d  threads %3d  pairs %3d  minor r > main r %3d (sign p %.3f, Wilcoxon p %.3f); "
            "chains %2d, minor r > main r in %2d (sign p %.2f);  median L minor/main %.2f (n %d)  median T minor/main %.2f (n %d)" % (
                label, len(secs), nsec, len(allt), n, k, pb, pw, len(cd), kc, pc,
                np.median(Ln[ok] / Lm[ok]) if ok.any() else np.nan, ok.sum(),
                np.median(Tn[okT] / Tm[okT]) if okT.any() else np.nan, okT.sum()))


# ================= detailed cases =================
PL_LAW = "LMC"


def detail(P, label, write=None):
    print("\n" + "=" * 100)
    print("CASE %s: sigma %.0f mm, prominence %.0f mm, stage (%s), k_s %.1f D, G %.2f, F %.2f, Wong-Parker; sections every 2 cm"
          % (label, P["sigma"] * 1e3, P["prom"] * 1e3, P["mode"], P["ks"] / D, P["G"], P["F"]))
    secs = run(P)
    pairs, allt = compare(secs)
    multi = [s for s in secs if sum(t.get("active", False) for t in s) >= 2]
    print("sections %d; threads found (incl. dry) %d; active threads (wet, Q_x > 0) %d; sections with >= 2 active threads %d; pairs %d"
          % (len(secs), sum(len(s) for s in secs), len(allt), len(multi), len(pairs)))
    print("threads found per section: " + " ".join("%d:%d" % (k, sum(len(s) == k for s in secs)) for k in range(1, 6)))
    print("dry threads (stage below their thalweg): %d; wet but below threshold (Q_x = 0): %d" % (
        sum(1 for s in secs for t in s if t["Qw"] == 0), sum(1 for s in secs for t in s if t["Qw"] > 0 and t["Qx"] == 0)))
    nd = sum(1 for s in multi for t in s if t.get("main") and t["hmax"] < max(u["hmax"] for u in s) - 1e-12)
    print("multi-thread sections in which the main (largest-discharge) thread is not the deepest: %d of %d" % (nd, len(multi)))
    PL = dict(P, law=PL_LAW)
    print("PER THREAD in sections with >= 2 active threads (M = main). share of Q_w; h_max, hbar [mm]; W [cm]; theta mean, thalweg;")
    print("Q_x [m3/s solids] (WP; LMC); I = net lateral input to the zone h >= F h_max [m2/s]; r = I/Q_x [1/m] (WP; LMC); L_fill [m]; T_fill [s]")
    print("%6s %6s %2s %6s %5s %5s %5s %6s %6s %9s %9s %10s %7s %7s %7s %8s" % (
        "x", "y", "", "share", "hmax", "hbar", "W", "th_m", "th_t", "Q_x WP", "Q_x LMC", "I", "r", "r LMC", "L_fill", "T_fill"))
    rows = []
    for s in multi:
        j = int(np.argmin(np.abs(x - s[0]["x"])))
        sl = section(j, PL)
        for t, tl in zip(s, sl):
            if not t.get("active"):
                continue
            print("%6.3f %6.3f %2s %6.3f %5.2f %5.2f %5.1f %6.3f %6.3f %9.3g %9.3g %10.3g %7.2f %7.2f %7.3g %8.3g" % (
                t["x"], t["y"], "M" if t["main"] else "", t["share"], t["hmax"] * 1e3, t["hbar"] * 1e3, t["W"] * 100,
                t["th_mean"], t["th_thal"], t["Qx"], tl["Qx"], t["I"], t["r"], tl["r"], t["L"], t["T"]))
            rows.append([t["x"], t["y"], int(t["main"]), t["share"], t["hmax"], t["hbar"], t["W"], t["th_mean"], t["th_thal"],
                         t["Qx"], tl["Qx"], t["I"], t["r"], t["L"], t["T"], tl["r"]])
    if write and rows:
        np.savetxt(write, np.array(rows), delimiter=",", fmt="%.6g",
                   header="x_m,y_m,main,share,hmax_m,hbar_m,W_m,theta_mean,theta_thalweg,Qx_WP_m3s,Qx_LMC_m3s,I_m2s,r_per_m,Lfill_m,Tfill_s,r_LMC_per_m")
        print("(written to %s)" % write)
    if pairs:
        sh_m = [m["share"] for m, t in pairs]; sh_n = [t["share"] for m, t in pairs]
        print("DISCHARGE SHARE: main median %.2f (range %.2f to %.2f); minor median %.3f (range %.3f to %.3f); n pairs %d"
              % (np.median(sh_m), np.min(sh_m), np.max(sh_m), np.median(sh_n), np.min(sh_n), np.max(sh_n), len(pairs)))
        print("MAIN AGAINST MINOR, paired within sections (one pair per minor thread; sections 2 cm apart share threads, so the")
        print("pairs are NOT independent): medians, and the number of pairs in which minor > main")
        for nm, key in (("r = I/Q_x [1/m]", "r"), ("L_fill [m]", "L"), ("T_fill [s]", "T"), ("theta_mean", "th_mean"),
                        ("theta_thal", "th_thal"), ("h_max [mm]", "hmax"), ("W [cm]", "W"), ("Q_x [m3/s]", "Qx"), ("I [m2/s]", "I")):
            a = np.array([m[key] for m, t in pairs]); b = np.array([t[key] for m, t in pairs])
            ok = np.isfinite(a) & np.isfinite(b)
            sc = 1e3 if key == "hmax" else (100 if key == "W" else 1)
            print("  %-16s main %10.4g  minor %10.4g  minor > main in %d of %d" % (
                nm, np.median(a[ok]) * sc, np.median(b[ok]) * sc, np.sum(b[ok] > a[ok]), ok.sum()))
        print("  I <= 0 (no net lateral input to the thalweg zone): main %d of %d, minor %d of %d" % (
            sum(m["I"] <= 0 for m, t in pairs), len(pairs), sum(t["I"] <= 0 for m, t in pairs), len(pairs)))
    print(summary(secs, label))
    print(summary(run(dict(P, G=0.88)), label + " but G 0.88"))
    print(summary(run(PL), label + " but LMC transport"))
    A = np.array([[t["r"], t["share"], t["hmax"], t["th_mean"], t["T"], t["W"]] for t in allt])
    print("ACROSS ALL ACTIVE THREADS (every section, single-thread sections included; n %d):" % len(A))
    for nm, c in (("discharge share", 1), ("h_max", 2), ("theta_mean", 3), ("wet width W", 5)):
        rho, pv = spearmanr(A[:, 0], A[:, c])
        ok = np.isfinite(A[:, 4])
        rho2, pv2 = spearmanr(A[ok, 4], A[ok, c])
        print("  Spearman: r vs %-16s rho %+.2f (p %.2g, n %d);  T_fill vs it rho %+.2f (p %.2g, n %d)" % (
            nm, rho, pv, len(A), rho2, pv2, ok.sum()))
    if len(multi):
        B = np.array([[t["r"], t["share"], t["hmax"], t["th_mean"], t["T"], t["W"]] for s in multi for t in s if t.get("active")])
        for nm, c in (("discharge share", 1), ("h_max", 2), ("theta_mean", 3), ("wet width W", 5)):
            rho, pv = spearmanr(B[:, 0], B[:, c])
            ok = np.isfinite(B[:, 4])
            rho2, pv2 = spearmanr(B[ok, 4], B[ok, c])
            print("  multi-thread sections only: r vs %-16s rho %+.2f (p %.2g, n %d);  T_fill vs it rho %+.2f (n %d)" % (
                nm, rho, pv, len(B), rho2, ok.sum()))
    return secs


def along(P, label):
    print("\n" + "=" * 100)
    print("ALONG THE FLUME, case %s: sections every 1 cm. Threads linked section to section by the nearest active thread" % label)
    print("within JUMP = %.0f cm (scan_geometry.py); a thread ENDS at a section where no active thread lies within JUMP in" % (JUMP * 100))
    print("either of the next two sections (a gap of one section is bridged; PROPOSED). The last 2 cm of the reach cannot end.")
    s1 = run(P, dx=0.01)
    act = [[t for t in s if t.get("active")] for s in s1]
    xs = np.array([s[0]["x"] for s in s1])
    ends, cont = [], []
    for k in range(len(act) - 2):
        for t in act[k]:
            nxt = [u for kk in (k + 1, k + 2) for u in act[kk] if abs(u["y"] - t["y"]) <= JUMP]
            (cont if nxt else ends).append(t)
    print("active thread-sections %d; ends %d (minor %d, main %d); continuing %d (minor %d)" % (
        sum(len(a) for a in act[:-2]), len(ends), sum(not t["main"] for t in ends), sum(t["main"] for t in ends),
        len(cont), sum(not t["main"] for t in cont)))
    for lab, grp in (("ending", ends), ("continuing", cont)):
        for mm, nm in ((False, "minor"), (True, "main")):
            v = np.array([t["r"] for t in grp if t["main"] == mm])
            sh = np.array([t["share"] for t in grp if t["main"] == mm])
            if len(v):
                print("  %-10s %-5s n %3d  r median %.3g [1/m] (quartiles %.3g, %.3g); L_fill median %.3g m; share median %.3f" % (
                    lab, nm, len(v), np.median(v), *np.percentile(v, [25, 75]),
                    np.nanmedian([t["L"] for t in grp if t["main"] == mm]), np.median(sh)))
    ve = np.array([t["r"] for t in ends if not t["main"]]); vc = np.array([t["r"] for t in cont if not t["main"]])
    if len(ve) and len(vc):
        print("  minor threads, ending against continuing, r: Mann-Whitney p = %.3g (n %d, %d)" % (
            mannwhitneyu(ve, vc).pvalue, len(ve), len(vc)))
    print("  every ending thread: its last section x, y, main/minor, share, h_max [mm], r [1/m], L_fill [m]; r of the same")
    print("  thread 1 and 2 cm upstream where linked; the nearest active thread in the next section (a main thread 'ending'")
    print("  is usually a thalweg jump of > 2 cm, not a thread dying; a minor thread whose nearest next thread is a few cm")
    print("  away has joined it at a confluence)")
    for t in ends:
        k = int(np.argmin(np.abs(xs - t["x"])))
        up, cur = [], t
        for kk in (k - 1, k - 2):
            if kk < 0:
                break
            c = [u for u in act[kk] if abs(u["y"] - cur["y"]) <= JUMP]
            if not c:
                break
            cur = min(c, key=lambda u: abs(u["y"] - cur["y"]))
            up.append("%.2f" % cur["r"])
        near = min(act[k + 1], key=lambda u: abs(u["y"] - t["y"])) if act[k + 1] else None
        print("    x %.3f y %.3f %-5s share %.3f hmax %.2f r %6.2f L %7.3g | upstream r %-12s | next: %s" % (
            t["x"], t["y"], "main" if t["main"] else "minor", t["share"], t["hmax"] * 1e3, t["r"], t["L"], ",".join(up) or "-",
            "y %.3f (%.1f cm away) share %.3f (%s)" % (near["y"], abs(near["y"] - t["y"]) * 100, near["share"],
                                                     "main" if near["main"] else "minor") if near else "none"))
    return s1


tag = "_dem2" if DEM2 else ""
P = dict(DEFAULT)
detail(P, "A (sigma 10, prom 2: scan_geometry's threshold)", write="threads_test_threads_A%s.csv" % tag)
detail(dict(P, prom=0.001), "B (sigma 10, prom 1)", write="threads_test_threads_B%s.csv" % tag)
detail(dict(P, sigma=0.005, prom=0.001), "C (sigma 5, prom 1)", write="threads_test_threads_C%s.csv" % tag)

print("\n" + "=" * 100)
print("SENSITIVITY GRID (r = I/Q_x; sign test of minor r > main r; L and T ratios minor/main where both defined). G scales I exactly")
print("(both lateral terms carry G), so it multiplies L_fill and T_fill by 0.25/0.88 and leaves every comparison unchanged.")
for sig in (0.005, 0.010, 0.020):
    for prom in (0.001, 0.002, 0.003):
        for mode in ("a", "b"):
            for ks in (6.8 * D, 2.5 * D):
                for F in (0.5, 0.6, 0.75):
                    pp = dict(P, sigma=sig, prom=prom, mode=mode, ks=ks, F=F)
                    print(summary(run(pp), "sig %2.0f prom %.0f stage %s ks %.1fD F %.2f" % (sig * 1e3, prom * 1e3, mode, ks / D, F)))

along(dict(P, prom=0.001), "B (sigma 10, prom 1)")
along(dict(P, sigma=0.005, prom=0.001), "C (sigma 5, prom 1)")
