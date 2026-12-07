"""Stress, flow angle, bed-load vectors, Exner tendency and THREAD-MARGIN flux budgets from a field run.
Built on the laboratory agent's docs/analysis-bar-field/analyze.py (version 2026-12-07 01:27:36; copy kept
as analyze_lab_copy.py): the gridding, the stress, Shields stress, bed-load magnitude and vector, the
cross-valley terms and the Exner tendency are its definitions. NEW here: the threads and their margins.

Run: /home/awickert/anaconda3/bin/python -I analyze_field.py runs/NAME.npz [--save]
Writes derived/NAME.out (this printout), derived/NAME_threads.csv (one row per thread per section) and,
with --save, derived/NAME_fields.npz (float32 grids for figures).

INPUT: centroid fields; the MEAN OF THE LAST TWO OUTPUTS (their difference printed as convergence).
GRID: mean of the 4 triangles of each square cell of side dx (no interpolation), as the lab script.
DEFINITIONS (x down-valley, y across; rho 1000, g 9.81, R 1.65, D 0.045 m, theta_c 0.0495):
  wet: h > H_WET = 0.01 m (PROPOSED; 10 x ANUGA's minimum height). u = (uh, vh) / h on wet cells, else 0.
  bed slopes: central differences of the bed after a Gaussian of sigma = 1 cell (as the lab script).
  flow angle phi = atan2(v, u) against down-valley.
  tau = rho g n^2 |u| u / h^(1/3) (ANUGA's friction law); theta = |tau| / (rho R g D).
  tau_DS = rho g h S_V, S_V = 0.005 the valley slope; ratio tau / tau_DS.
  q = 3.97 sqrt(R g D^3) (theta - theta_c)^1.5 (Wong and Parker 2006), 0 below theta_c or dry.
  bed-load vector q_vec = q s - G q (dz/dn) n - l_d (dq/dn) n, s = u/|u|, n = (-sin phi, cos phi).
  Gravity coefficient, two forms: G = 0.25; G = r / sqrt(theta), r = 0.5 (theta floored at theta_c).
  Diffusion length l_d = lambda G, lambda = 0.12 D (laminar flume work, Abramian et al. 2019 as read by an
    earlier agent; ASSUMED at field scale), and l_d = 0.
  Cross-valley (y) components: A = q sin phi (advection by turning flow), Gy = -G q dz/dn cos phi (gravity
    acting on stress-driven load), Dy = -l_d dq/dn cos phi (diffusion); qy = A + Gy + Dy.
  Exner tendency E = -div(q_vec) [m/s of solids]; positive = deposition.
WINDOW: x from L to nL L - 0.25 L (one wavelength below the inlet; 0.25 L above the start of the fade-out),
  PROPOSED. Periodicity check: depth at x against x + L where both lie in the bar field (x <= nL L - 0.1 L).
THREADS (PROPOSED), per grid column (cross-section) in the window:
  transporting cells: wet and theta > theta_c. A thread section is a contiguous run of transporting cells,
  split at any bar crest inside it (a local maximum of the bed along y on a cell of the construction class
  'bar top'), so a thread is the transporting zone around one thalweg, bounded by threshold lines or bar
  tops. Sections of fewer than 3 cells are dropped.
  Per thread section: width b (cells x dx), mean depth h_mean, greatest depth h_max, b / h_mean, water
  discharge Q_th = sum(uh) dx, section-mean theta / theta_c and thalweg (deepest cell) theta / theta_c,
  downstream load Q_s = sum(q_x) dx.
  Edge type: 'thr' (bounded by a cell below threshold), 'bar' (split at a bar crest), 'wall' (the domain side).
  MARGIN LINE: on each side, the first cell from the edge inward with h >= 0.5 h_max (PROPOSED).
  Margin strip: the cells from the edge to the margin line (inclusive).
  INWARD flux at the margin line: F = s qy, s = +1 on the left (low-y) margin, -1 on the right, i.e.
  positive towards the thread's interior. With zero flux at a threshold edge, F > 0 means the strip loses
  load to the interior (the margin is cut, the thread widens); F < 0 means the strip gains (it accretes,
  the thread narrows). Each term (A, Gy, Dy) is reported with the same sign convention.
  Also: E_strip, the mean Exner tendency over the strip (which also holds the downstream divergence).
  dthds: section mean of the along-stream derivative of theta / theta_c (s . grad theta, theta smoothed by
  one cell) [1/m]: > 0 where the thread accelerates (flow converging onto it), < 0 where it decelerates.
  Normalized: F / q_line (q at the margin line): the net deflection of the load towards the interior,
  = sin(phi) s - G (dz/dn) cos(phi) s - ...: zero is balance.
"""
import argparse
import os
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fieldbars as fb  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("run")
ap.add_argument("--save", action="store_true")
ap.add_argument("--quiet", action="store_true")
a = ap.parse_args()
tag = os.path.basename(a.run).replace(".npz", "")
os.makedirs("derived", exist_ok=True)
out = open(os.path.join("derived", tag + ".out"), "w")


def say(*s):
    t = " ".join(str(v) for v in s)
    if not a.quiet:
        print(t)
    out.write(t + "\n")


d = np.load(a.run, allow_pickle=True)
P = d["P"][0]
nL = float(d["nL"])
dx = float(d["dx"])
D = float(d["D"])
n_man = float(d["n"])
Q = float(d["Q"])
rho, g, R = 1000.0, 9.81, 1.65
TH_C = 0.0495
S_V = P["S_V"]
H_WET = 0.01
LAMBDA = 0.12 * D
say(__doc__)
say("RUN %s; dx %.3g m; D %.3g m; n %.4f; Q %.1f m3/s; bar parameters %s" % (a.run, dx, D, n_man, Q, P))
say("plane-bed normal depth for Q / W: %.3f m; threshold depth h_t %.3f m" % (float(d["h_n"]), fb.H_T))

# convergence
t = d["t"]
fl = d["flows"]
say("CONVERGENCE: outputs at t =", " ".join("%.0f" % v for v in t[-4:]), "s")
say("  discharge through sections x =", " ".join("%.0f" % v for v in d["xs"]), "m at the last output:",
    " ".join("%.4g" % v for v in fl[-1]), "m3/s; inflow %.4g; relative change since the output before: %s" % (
        Q, " ".join("%+.1e" % v for v in (fl[-1] - fl[-2]) / np.maximum(np.abs(fl[-1]), 1e-30))))
say("  water volume last two outputs: %.7g, %.7g m3 (relative change %.1e)" % (
    d["vol"][-2], d["vol"][-1], (d["vol"][-1] - d["vol"][-2]) / d["vol"][-1]))
hA, hB = d["h"][-2], d["h"][-1]
wB = (hA > H_WET) | (hB > H_WET)
say("  depth change between the last two outputs over wet cells: max %.2e m, mean %.2e m" % (
    np.abs(hB - hA)[wB].max(), np.abs(hB - hA)[wB].mean()))

# grid
xc, yc = d["x"], d["y"]
ix = np.floor(xc / dx + 1e-9).astype(int)
iy = np.floor(yc / dx + 1e-9).astype(int)
nx, ny = ix.max() + 1, iy.max() + 1


def grid(v):
    G = np.zeros((ny, nx))
    np.add.at(G, (iy, ix), v)
    return G / 4.0


h = grid(0.5 * (d["h"][-1] + d["h"][-2]))
uh = grid(0.5 * (d["uh"][-1] + d["uh"][-2]))
vh = grid(0.5 * (d["vh"][-1] + d["vh"][-2]))
z = grid(d["z"])
xg = (np.arange(nx) + 0.5) * dx
yg = (np.arange(ny) + 0.5) * dx
X, Y = np.meshgrid(xg, yg)
wet = h > H_WET
u = np.where(wet, uh / np.maximum(h, H_WET), 0.0)
v = np.where(wet, vh / np.maximum(h, H_WET), 0.0)
sp = np.hypot(u, v)
dzdy, dzdx = np.gradient(gaussian_filter(z, 1.0), dx)
phi = np.degrees(np.arctan2(v, u))
tx = rho * g * n_man ** 2 * sp * u / np.maximum(h, H_WET) ** (1 / 3)
ty = rho * g * n_man ** 2 * sp * v / np.maximum(h, H_WET) ** (1 / 3)
tau = np.where(wet, np.hypot(tx, ty), 0.0)
tau_ds = rho * g * h * S_V
theta = tau / (rho * R * g * D)
q = np.where(wet, 3.97 * np.sqrt(R * g * D ** 3) * np.clip(theta - TH_C, 0, None) ** 1.5, 0.0)
Fr = np.where(wet, sp / np.sqrt(g * np.maximum(h, H_WET)), 0.0)
cls = fb.region_labels(X, Y, P, nL)   # construction classes: 0 thalweg 1 scour 2 bar top 3 stoss 4 lee 5 margin
_, parts = fb.field_bed(X, Y, P, nL)
L = P["L"]
WX = (L, nL * L - 0.25 * L)
win = (X >= WX[0]) & (X <= WX[1])
say("WINDOW x %.0f to %.0f m (%d columns)" % (WX[0], WX[1], int(np.sum(win[0]))))

# periodicity
sh = int(round(L / dx))
cols = np.where((xg >= WX[0]) & (xg + L <= nL * L - 0.1 * L))[0]
if len(cols):
    hh1, hh2 = h[:, cols], h[:, cols + sh]
    m_ = (hh1 > H_WET) | (hh2 > H_WET)
    say("PERIODICITY: depth at x against x + L over %d columns: mean |dh| %.3f m, mean h %.3f m, corr %.4f" % (
        len(cols), np.abs(hh1 - hh2)[m_].mean(), hh1[m_].mean(), np.corrcoef(hh1[m_], hh2[m_])[0, 1]))

W = win & wet
tr = win & (q > 0)
pc = lambda f, m: " ".join("%.3g" % val for val in np.percentile(f[m], [10, 25, 50, 75, 90]))
say("\nFLOW in the window (p10/25/50/75/90 over wet cells; wet = %.3f of the window)" % (W.sum() / win.sum()))
say("  depth h [m]:          ", pc(h, W))
say("  speed |u| [m/s]:      ", pc(sp, W))
say("  Froude:               ", pc(Fr, W))
say("  flow angle phi [deg]: ", pc(phi, W), "; |phi|:", pc(np.abs(phi), W))
say("  theta / theta_c:      ", pc(theta / TH_C, W), "; share of WINDOW transporting: %.3f" % (tr.sum() / win.sum()))
bt = win & (cls == 2)
say("STAGE AGAINST BAR TOPS (construction class 'bar top', %d cells): depth p10/50/90 %s m; share wet %.3f; share with h > 0.1 m %.3f; share transporting %.3f; median depth / H %.3f" % (
    bt.sum(), " ".join("%.3f" % val for val in np.percentile(h[bt], [10, 50, 90])), np.mean(h[bt] > H_WET),
    np.mean(h[bt] > 0.1), np.mean(q[bt] > 0), np.median(h[bt]) / P["H"]))
NAMES = {0: "thalweg", 1: "confluence scour", 2: "bar top", 3: "bar head (stoss)", 4: "lee face", 5: "margin (flank)"}
say("  by construction class: share of window, median h [m], median theta/theta_c, share transporting, median |phi| [deg]")
for k, nm in NAMES.items():
    m_ = win & (cls == k)
    if m_.sum():
        say("    %-18s %.3f  %.3f  %.3f  %.3f  %.2f" % (nm, m_.sum() / win.sum(), np.median(h[m_]), np.median(theta[m_] / TH_C),
                                                  np.mean(q[m_] > 0), np.median(np.abs(phi[m_]))))

say("\nSTRESS AGAINST THE DEPTH-SLOPE PRODUCT tau / (rho g h S_V), S_V = %.4f, wet cells:" % S_V)
ratio = np.where(W, tau / np.maximum(tau_ds, 1e-30), np.nan)
say("  ratio p10/25/50/75/90:", pc(ratio, W), "; transporting cells:", pc(ratio, tr) if tr.sum() else "none")
for lo, hi in ((0.01, 0.1), (0.1, 0.3), (0.3, 0.6), (0.6, 1.0), (1.0, 1.5), (1.5, 99)):
    m_ = W & (h >= lo) & (h < hi)
    if m_.sum() > 10:
        say("  depth %4.2f to %5.2f m: n %6d, ratio median %.3f (IQR %.3f to %.3f)" % (
            lo, hi, m_.sum(), np.median(ratio[m_]), *np.percentile(ratio[m_], [25, 75])))
qds = np.where(wet, 3.97 * np.sqrt(R * g * D ** 3) * np.clip(tau_ds / (rho * R * g * D) - TH_C, 0, None) ** 1.5, 0)
say("  load-weighted: sum q(tau) / sum q(tau_DS) over the window = %.3f" % (q[win].sum() / max(qds[win].sum(), 1e-30)))

# bed-load vectors for the cases
dqdy, dqdx = np.gradient(q, dx)
sx_ = np.where(sp > 0, u / np.maximum(sp, 1e-30), 1.0)
sy_ = np.where(sp > 0, v / np.maximum(sp, 1e-30), 0.0)
A_HEL = 7.0
du_dy, du_dx = np.gradient(u, dx)
dv_dy, dv_dx = np.gradient(v, dx)
kap = np.where(sp > 0, (u ** 2 * dv_dx - v ** 2 * du_dy + u * v * (dv_dy - du_dx)) / np.maximum(sp, 1e-30) ** 3, 0.0)
CASES = [("G0.25_ld", "0.25", True, False), ("G0.25_ld0", "0.25", False, False),
         ("Gr_ld", "r", True, False), ("Gr_ld0", "r", False, False), ("G0.25_ld_hel", "0.25", True, True)]
say("\nCASES: G0.25 / Gr = 0.5/sqrt(theta); ld = lambda G, ld0 = no diffusion; hel = near-bed direction phi + atan(%.0f h kappa)"
    " (Engelund-type helical deflection, A = 7 PROPOSED as the lab agent's; kappa the streamline curvature)." % A_HEL)
say("  helical deflection on transporting cells [deg] p10/50/90: %s" % (pc(np.degrees(np.arctan(A_HEL * h * kap)), tr) if tr.sum() else "none"))
res = {}
for name, gk, use_ld, hel in CASES:
    Gc = 0.25 * np.ones_like(theta) if gk == "0.25" else 0.5 / np.sqrt(np.maximum(theta, TH_C))
    l_d = LAMBDA * Gc if use_ld else 0.0 * Gc
    if hel:
        ph = np.arctan2(v, u) + np.arctan(A_HEL * h * kap)
        s_x, s_y = np.where(sp > 0, np.cos(ph), 1.0), np.where(sp > 0, np.sin(ph), 0.0)
    else:
        s_x, s_y = sx_, sy_
    n_x, n_y = -s_y, s_x
    dzdn = dzdx * n_x + dzdy * n_y
    dqdn = dqdx * n_x + dqdy * n_y
    qx = q * s_x - Gc * q * dzdn * n_x - l_d * dqdn * n_x
    qy = q * s_y - Gc * q * dzdn * n_y - l_d * dqdn * n_y
    E = -(np.gradient(qx, dx, axis=1) + np.gradient(qy, dx, axis=0))
    res[name] = dict(E=E, A=q * s_y, Gy=-Gc * q * dzdn * n_y, Dy=-l_d * dqdn * n_y, qx=qx, qy=qy,
                     sx=s_x, sy=s_y, nx=n_x, ny=n_y, Gn=-Gc * q * dzdn, Dn=-l_d * dqdn, Gc=Gc)
    qm = q[win].mean()
    say("  %-13s Exner over the window: mean |E| %.3g m/s; mean |E| L / mean(q) = %.3f; window net E %.3g m3/s (inflow of load across x=L: %.3g m3/s)" % (
        name, np.abs(E[win]).mean(), np.abs(E[win]).mean() * L / max(qm, 1e-30), E[win].sum() * dx * dx,
        qx[:, np.argmin(np.abs(xg - WX[0]))].sum() * dx))

# threads
rows = []
zsm = z
dthy, dthx = np.gradient(gaussian_filter(theta, 1.0), dx)   # inward margin normal: up the gradient of theta
for j in np.where((xg >= WX[0]) & (xg <= WX[1]))[0]:
    T = tr[:, j]
    if not T.any():
        continue
    # crests: local maxima of the bed along y on construction bar tops
    zc = zsm[:, j]
    crest = np.zeros(ny, bool)
    crest[1:-1] = (zc[1:-1] >= zc[:-2]) & (zc[1:-1] >= zc[2:]) & (cls[1:-1, j] == 2)
    seg = T & ~crest
    k = 0
    while k < ny:
        if not seg[k]:
            k += 1
            continue
        k0 = k
        while k < ny and seg[k]:
            k += 1
        k1 = k - 1
        if k1 - k0 + 1 < 3:
            continue

        def etype(kk):
            if kk < 0 or kk >= ny:
                return "wall"
            return "bar" if (crest[kk] and T[kk]) else "thr"
        el, er = etype(k0 - 1), etype(k1 + 1)
        hs = h[k0:k1 + 1, j]
        hmax = hs.max()
        kmx = k0 + int(np.argmax(hs))
        rec = dict(x=xg[j], y0=yg[k0], y1=yg[k1], b=(k1 - k0 + 1) * dx, h_mean=hs.mean(), h_max=hmax,
                   Q_th=uh[k0:k1 + 1, j].sum() * dx, th_mean=theta[k0:k1 + 1, j].mean() / TH_C,
                   th_thalweg=theta[kmx, j] / TH_C, edge_L=el, edge_R=er,
                   phi_Q=np.degrees(np.arctan2(vh[k0:k1 + 1, j].sum(), uh[k0:k1 + 1, j].sum())))
        rec["b_perp"] = rec["b"] * abs(np.cos(np.radians(rec["phi_Q"])))
        # along-stream change of theta / theta_c [1/m], section mean of s . grad(theta) (smoothed theta)
        rec["dthds"] = float(np.mean(sx_[k0:k1 + 1, j] * dthx[k0:k1 + 1, j] + sy_[k0:k1 + 1, j] * dthy[k0:k1 + 1, j])) / TH_C
        for name in res:
            rec["Qs_" + name] = res[name]["qx"][k0:k1 + 1, j].sum() * dx
        for side, sgn in (("L", 1), ("R", -1)):
            if sgn == 1:
                kk = k0
                while kk < kmx and h[kk, j] < 0.5 * hmax:
                    kk += 1
                strip = slice(k0, kk + 1)
            else:
                kk = k1
                while kk > kmx and h[kk, j] < 0.5 * hmax:
                    kk -= 1
                strip = slice(kk, k1 + 1)
            rec["wstrip_" + side] = (strip.stop - strip.start) * dx
            rec["dzdy_" + side] = sgn * dzdy[kk, j]      # positive: bed rises towards the edge
            rec["phi_" + side] = sgn * phi[kk, j]         # positive: flow towards the interior
            rec["q_" + side] = q[kk, j]
            gm = np.array([dthy[kk, j], dthx[kk, j]])
            gm = gm / max(np.hypot(*gm), 1e-30)          # (y, x) components of the inward margin normal
            rec["nm_angle_" + side] = np.degrees(np.arctan2(gm[0], gm[1]))
            rec["dzdm_" + side] = dzdy[kk, j] * gm[0] + dzdx[kk, j] * gm[1]   # bed slope along the inward normal
            for name, Rr in res.items():
                sn = Rr["sx"][kk, j] * gm[1] + Rr["sy"][kk, j] * gm[0]
                nn = Rr["nx"][kk, j] * gm[1] + Rr["ny"][kk, j] * gm[0]
                rec["phim_%s_%s" % (side, name)] = np.degrees(np.arcsin(np.clip(sn, -1, 1)))
                rec["Am_%s_%s" % (side, name)] = q[kk, j] * sn
                rec["Gm_%s_%s" % (side, name)] = Rr["Gn"][kk, j] * nn
                rec["Dm_%s_%s" % (side, name)] = Rr["Dn"][kk, j] * nn
                rec["Fm_%s_%s" % (side, name)] = Rr["qx"][kk, j] * gm[1] + Rr["qy"][kk, j] * gm[0]
                rec["A_%s_%s" % (side, name)] = sgn * Rr["A"][kk, j]
                rec["G_%s_%s" % (side, name)] = sgn * Rr["Gy"][kk, j]
                rec["D_%s_%s" % (side, name)] = sgn * Rr["Dy"][kk, j]
                rec["F_%s_%s" % (side, name)] = sgn * Rr["qy"][kk, j]
                rec["E_%s_%s" % (side, name)] = Rr["E"][strip, j].mean()
        rows.append(rec)

import csv  # noqa: E402
keys = list(rows[0].keys()) if rows else []
with open(os.path.join("derived", tag + "_threads.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys)
    w.writeheader()
    for r_ in rows:
        w.writerow(r_)
say("\nTHREAD SECTIONS: %d over %d columns (derived/%s_threads.csv)" % (len(rows), int(np.sum(win[0])), tag))
if rows:
    arr = lambda k: np.array([r_[k] for r_ in rows])
    nper = len(rows) / np.sum((xg >= WX[0]) & (xg <= WX[1]))
    say("  threads per section (mean): %.2f" % nper)
    for k in ("b", "b_perp", "phi_Q", "h_mean", "h_max", "Q_th", "th_mean", "th_thalweg", "Qs_Gr_ld"):
        say("  %-11s p10/25/50/75/90: %s" % (k, " ".join("%.3g" % val for val in np.percentile(arr(k), [10, 25, 50, 75, 90]))))
    bh = arr("b") / arr("h_mean")
    say("  %-11s p10/25/50/75/90: %s" % ("b/h_mean", " ".join("%.3g" % val for val in np.percentile(bh, [10, 25, 50, 75, 90]))))
    eL, eR = arr("edge_L"), arr("edge_R")
    say("  edges: threshold %d, bar crest %d, wall %d" % (np.sum(eL == "thr") + np.sum(eR == "thr"),
                                                        np.sum(eL == "bar") + np.sum(eR == "bar"), np.sum(eL == "wall") + np.sum(eR == "wall")))
    say("\nMARGIN FLUXES at the margin line (h = 0.5 h_max), threshold-bounded margins only; inward positive [m2/s]:")
    for name in res:
        F, Aa, Gg, Dd, Es, qq = [], [], [], [], [], []
        for side in ("L", "R"):
            m_ = arr("edge_" + side) == "thr"
            F += list(arr("F_%s_%s" % (side, name))[m_])
            Aa += list(arr("A_%s_%s" % (side, name))[m_])
            Gg += list(arr("G_%s_%s" % (side, name))[m_])
            Dd += list(arr("D_%s_%s" % (side, name))[m_])
            Es += list(arr("E_%s_%s" % (side, name))[m_])
            qq += list(arr("q_" + side)[m_])
        F, Aa, Gg, Dd, Es, qq = map(np.array, (F, Aa, Gg, Dd, Es, qq))
        if len(F) == 0:
            continue
        say("  %-13s n %d: A median %.3g (mean %.3g), G median %.3g (mean %.3g), D median %.3g; net F median %.3g mean %.3g; "
            "share F > 0 (margin cut) %.3f; sum F / sum q_line %.3f; E_strip median %.3g, share E_strip < 0 (strip eroding) %.3f" % (
                name, len(F), np.median(Aa), Aa.mean(), np.median(Gg), Gg.mean(), np.median(Dd), np.median(F), F.mean(),
                np.mean(F > 0), F.sum() / max(qq.sum(), 1e-30), np.median(Es), np.mean(Es < 0)))

    say("\nMARGIN FLUXES in the MARGIN FRAME (normal = gradient of smoothed theta, inward), threshold-bounded margins [m2/s]:")
    for name in res:
        cols_ = {}
        for key in ("Am", "Gm", "Dm", "Fm", "phim"):
            vals = []
            for side in ("L", "R"):
                m_ = arr("edge_" + side) == "thr"
                vals += list(arr("%s_%s_%s" % (key, side, name))[m_])
            cols_[key] = np.array(vals)
        qq = np.concatenate([arr("q_" + sd)[arr("edge_" + sd) == "thr"] for sd in ("L", "R")])
        if len(qq) == 0:
            continue
        say("  %-13s n %d: flow angle into thread phim median %.2f deg (IQR %.2f to %.2f); A median %.3g, G median %.3g, D median %.3g; "
            "net F median %.3g; share F > 0 (margin cut) %.3f; sum F / sum q_line %.3f; sum G / sum q_line %.4f" % (
                name, len(qq), np.median(cols_["phim"]), *np.percentile(cols_["phim"], [25, 75]), np.median(cols_["Am"]),
                np.median(cols_["Gm"]), np.median(cols_["Dm"]), np.median(cols_["Fm"]), np.mean(cols_["Fm"] > 0),
                cols_["Fm"].sum() / max(qq.sum(), 1e-30), cols_["Gm"].sum() / max(qq.sum(), 1e-30)))

# one-line summary for collect.py
import json  # noqa: E402
SUM = dict(tag=tag, Q=Q, m=P["m"], L=L, Hr=P["H"] / fb.H_T, Sm=P["S_MARGIN"], W=P["W"], dx=dx, h_n=float(d["h_n"]),
           wet_share=float(W.sum() / win.sum()), tr_share=float(tr.sum() / win.sum()),
           bartop_h_over_H=float(np.median(h[bt]) / P["H"]), bartop_tr=float(np.mean(q[bt] > 0)),
           bartop_h_med=float(np.median(h[bt])),
           ratio_wet_med=float(np.nanmedian(ratio[W])), ratio_tr_med=float(np.nanmedian(ratio[tr])) if tr.sum() else None,
           load_ratio=float(q[win].sum() / max(qds[win].sum(), 1e-30)),
           lE_over_L={k: float(q[win].mean() / max(np.abs(res[k]["E"][win]).mean(), 1e-30) / L) for k in res},
           Qs_window_in={k: float(res[k]["qx"][:, np.argmin(np.abs(xg - WX[0]))].sum() * dx) for k in res},
           n_threads=len(rows))
if rows:
    for k in ("b", "b_perp", "h_mean", "h_max", "Q_th", "th_mean", "th_thalweg"):
        SUM[k + "_med"] = float(np.median(arr(k)))
    SUM["bh_med"] = float(np.median(arr("b_perp") / arr("h_mean")))
    SUM["threads_per_section"] = float(nper)
    for name in res:
        tot = {key: [] for key in ("Am", "Gm", "Dm", "Fm", "phim", "q", "E")}
        for side in ("L", "R"):
            m_ = arr("edge_" + side) == "thr"
            for key in ("Am", "Gm", "Dm", "Fm", "phim"):
                tot[key] += list(arr("%s_%s_%s" % (key, side, name))[m_])
            tot["q"] += list(arr("q_" + side)[m_])
            tot["E"] += list(arr("E_%s_%s" % (side, name))[m_])
        tot = {k: np.array(val) for k, val in tot.items()}
        if len(tot["q"]):
            qs_ = max(tot["q"].sum(), 1e-30)
            SUM["margin_" + name] = dict(n=int(len(tot["q"])), F_q=float(tot["Fm"].sum() / qs_), A_q=float(tot["Am"].sum() / qs_),
                                         G_q=float(tot["Gm"].sum() / qs_), D_q=float(tot["Dm"].sum() / qs_),
                                         share_F_pos=float(np.mean(tot["Fm"] > 0)), phim_med=float(np.median(tot["phim"])),
                                         E_strip_med=float(np.median(tot["E"])), share_E_neg=float(np.mean(tot["E"] < 0)))
json.dump(SUM, open(os.path.join("derived", tag + "_summary.json"), "w"), indent=1)

if a.save:
    keep = dict(X=X, Y=Y, z=z, h=h, u=u, v=v, phi=phi, tau=tau, theta=theta, q=q, ratio=np.nan_to_num(ratio), cls=cls,
                E_G025=res["G0.25_ld"]["E"], E_Gr=res["Gr_ld"]["E"], qx_Gr=res["Gr_ld"]["qx"], qy_Gr=res["Gr_ld"]["qy"],
                win=win, L=L)
    np.savez_compressed(os.path.join("derived", tag + "_fields.npz"),
                        **{k: (np.asarray(val, np.float32) if np.asarray(val).dtype.kind == "f" else val) for k, val in keep.items()})
    say("saved derived/%s_fields.npz" % tag)
