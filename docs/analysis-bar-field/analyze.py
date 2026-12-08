"""Shear stress, Shields stress, flow angle, bed-load vectors and the Exner tendency from an ANUGA run,
and the cross-stream balance on bar margins (flow steering against the gravity term).

Run: /home/awickert/anaconda3/envs/anuga/bin/python -I analyze.py runs/NAME.npz [--save]
Writes: derived/NAME.out (this printout) and, with --save, derived/NAME_fields.npz (gridded fields).

INPUT: centroid fields of run_anuga.py; the fields used are the MEAN OF THE LAST TWO OUTPUTS (the
difference between them is printed as the convergence measure).
GRID: the mesh is anuga.rectangular_cross (square cells of side dx, 4 triangles each); each field is
the mean of the 4 triangles of a cell: a regular grid of spacing dx, no interpolation.
DEFINITIONS (x down-valley, y across; rho = 1000 kg/m3, g = 9.81, R = 1.65, nu = 1e-6 m2/s):
  h depth; u = (uh, vh) / h where h > H_WET, else 0. H_WET = 1e-4 m * scale (PROPOSED: 10 x the
    solver's minimum height; 0.7 D at lab scale); 'wet' = h > H_WET.
  bed slope: gradient (central differences) of the cell bed after a Gaussian of sigma = 1 cell
    (PROPOSED, same for both beds).
  flow angle phi = atan2(v, u) [deg], against the down-valley (x) direction.
  tau = rho g n^2 |u| u / h^(1/3) (ANUGA's own friction law; vector); tau_DS = rho g h S_DS with
    S_DS = 0.0704 (the slope used so far in docs/analysis-bank-balance; the valley slope is 0.077,
    which would lower the ratio tau / tau_DS by 0.914).
  Shields theta = |tau| / (rho R g D).
  Bed load magnitude (Wong and Parker 2006, as in GRLP and cross_stream.py):
    q = 3.97 sqrt(R g D^3) (theta - 0.0495)^1.5, zero below theta_c = 0.0495 or where dry.
  Bed load VECTOR (the bed-slope correction of Struiksma et al. 1985 / Talmon et al. 1995 in its
  linear form, as used in cross_stream.py; references FROM MEMORY, not opened here):
    q_vec = q s - G q (dz/dn) n - l_d (dq/dn) n,
    s = u / |u| (flow direction), n = (-sin phi, cos phi) (normal, to the left of the flow),
    i.e. the direction of transport deviates from the flow by tan(psi) = - G dz/dn (+ diffusion);
    the streamwise bed-slope effect is NOT included (as before). G = 0.25 and 0.88 (as before);
    l_d = lambda G, lambda = 0.12 D (Abramian et al. 2019 as read by an agent; not read here).
  Exner tendency E = - div(q_vec) [m/s of solids; bed rate = E / (1 - porosity)].
  CROSS-STREAM TERMS (y components, valley frame) of the three parts:
    advection by the turning flow  A = q sin(phi);
    gravity term                   Gy = - G q (dz/dn) cos(phi);
    diffusion                      Dy = - l_d (dq/dn) cos(phi).
  MARGIN cells (PROPOSED): transporting (theta > theta_c) and |dz/dy| >= 0.02 (the 25th percentile of
    the scanned floor's cross slope is 0.021; scan_spectrum.out).
  phi_up = phi * sign(dz/dy) [deg]: positive where the flow climbs the flank (towards higher bed),
    which is the direction that opposes the gravity term. Needed: sin(phi_req) = G |dz/dy|.
  'advection offsets gravity within a factor of two': 0.5 <= A / (-Gy) <= 2.
REGIONS, one classifier for both beds (PROPOSED), on the bed detrended by a least-squares plane over
  the WETTED FLOOR of the analysis window (h > H_WET; so the scan's dry walls are left out) (z'), with slopes of z': lee face dz'/dx < -0.05; else bar head (stoss)
  dz'/dx > 0.01 and z' > median; else margin |dz'/dy| >= 0.02; else bar top z' >= 70th percentile;
  else deep thalweg / scour z' <= 10th percentile; else thalweg z' <= 30th percentile; else 'other'.
  The schematic also gets its construction classes (bars.region_labels).
SECONDARY (HELICAL) FLOW, a sensitivity: ANUGA gives the DEPTH-AVERAGED direction; in a curving flow the
  near-bed flow turns towards the center of curvature by tan(delta) = A h kappa (Engelund 1974; A about
  7 for a fully turbulent flow; FROM MEMORY, not opened), kappa = streamline curvature
  (u^2 v_x - v^2 u_y + u v (v_y - u_x)) / |u|^3 (positive turning left). Near-bed angle
  phi_b = phi + atan(A h kappa), A = 7 (PROPOSED; its validity at Re of order 100 is not known).
  The margin statistics are repeated with phi_b, and the transport direction follows phi_b.
MIGRATION / GROWTH: least-squares fit over the wetted floor of the window, E = a0 + a1 z' + a2 dz'/dx + a3 dz'/dy:
  growth rate a1 [1/s, solids], down-valley migration speed c_x = -a2, cross-valley c_y = -a3 [m/s,
  solids; divide by (1 - porosity) for the bed], and the fraction of the variance of E explained.
"""
import argparse
import os
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bars  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("run")
ap.add_argument("--save", action="store_true")
ap.add_argument("--xmax", type=float, default=None, help="upper end of the analysis window [m], for the mesh check")
ap.add_argument("--suffix", default="")
a = ap.parse_args()
tag = os.path.basename(a.run).replace(".npz", "") + a.suffix
os.makedirs("derived", exist_ok=True)
out = open(os.path.join("derived", tag + ".out"), "w")


def say(*s):
    t = " ".join(str(v) for v in s)
    print(t)
    out.write(t + "\n")


d = np.load(a.run, allow_pickle=True)
lam = float(d["scale"])
bed = str(d["bed"])
dx = float(d["dx"])
D = float(d["D"])
n_man = float(d["n"])
rho, g, R, nu = 1000.0, 9.81, 1.65, 1e-6
TH_C = 0.0495
S_DS = 0.0704
H_WET = 1e-4 * lam
LAMBDA = 0.12 * D
say(__doc__)
say("RUN", a.run, "bed", bed, "scale", lam, "dx %.4g m, D %.4g m, n %.5f, Q %.4g m3/s, H_WET %.3g m" % (
    dx, D, n_man, float(d["Q"]), H_WET))

# --- convergence of the run ---
t = d["t"]
fl = d["flows"]
say("CONVERGENCE: outputs at t =", " ".join("%.0f" % v for v in t[-4:]), "s")
say("  discharge through sections x =", " ".join("%.3f" % v for v in d["xs"]), "at the last output:",
    " ".join("%.4g" % v for v in fl[-1]), "m3/s; inflow %.4g; change of each since the output before: %s" % (
        float(d["Q"]), " ".join("%+.2e" % v for v in (fl[-1] - fl[-2]) / np.maximum(fl[-1], 1e-30))))
say("  water volume last two outputs: %.6g, %.6g m3 (relative change %.2e)" % (
    d["vol"][-2], d["vol"][-1], (d["vol"][-1] - d["vol"][-2]) / d["vol"][-1]))
hA, hB = d["h"][-2], d["h"][-1]
wetB = (hA > H_WET) | (hB > H_WET)
say("  depth change between the last two outputs over wet cells: max %.3g m, mean %.3g m, mean |dh|/h %.2e" % (
    np.abs(hB - hA)[wetB].max(), np.abs(hB - hA)[wetB].mean(), np.mean(np.abs(hB - hA)[wetB] / np.maximum(hB[wetB], H_WET))))

# --- grid: mean of the 4 triangles of each cell ---
x0, y0 = float(d["x0"]), float(d["y0"])
xc, yc = d["x"], d["y"]
ix = np.floor((xc - x0) / dx + 1e-9).astype(int)
iy = np.floor((yc - y0) / dx + 1e-9).astype(int)
nx, ny = ix.max() + 1, iy.max() + 1


def grid(v):
    G = np.zeros((ny, nx))
    np.add.at(G, (iy, ix), v)
    return G / 4.0


h = grid(0.5 * (d["h"][-1] + d["h"][-2]))
uh = grid(0.5 * (d["uh"][-1] + d["uh"][-2]))
vh = grid(0.5 * (d["vh"][-1] + d["vh"][-2]))
z = grid(d["z"])
X, Y = np.meshgrid(x0 + (np.arange(nx) + 0.5) * dx, y0 + (np.arange(ny) + 0.5) * dx)
wet = h > H_WET
u = np.where(wet, uh / np.maximum(h, H_WET), 0.0)
v = np.where(wet, vh / np.maximum(h, H_WET), 0.0)
sp = np.hypot(u, v)
zs = gaussian_filter(z, 1.0)
dzdy, dzdx = np.gradient(zs, dx)
phi = np.degrees(np.arctan2(v, u))
tx = rho * g * n_man ** 2 * sp * u / np.maximum(h, H_WET) ** (1 / 3)
ty = rho * g * n_man ** 2 * sp * v / np.maximum(h, H_WET) ** (1 / 3)
tau = np.where(wet, np.hypot(tx, ty), 0.0)
tau_ds = rho * g * h * S_DS
theta = tau / (rho * R * g * D)
q = np.where(wet, 3.97 * np.sqrt(R * g * D ** 3) * np.clip(theta - TH_C, 0, None) ** 1.5, 0.0)
Fr = np.where(wet, sp / np.sqrt(g * np.maximum(h, H_WET)), 0.0)
Re = sp * h / (nu * lam ** 1.5)  # lab-equivalent Reynolds number for scaled runs

# analysis window
if bed == "schematic":
    P = bars.scaled(lam) if lam != 1 else dict(bars.LAB)
    WX = (1.0 * P["L"], X.max() - 0.1 * P["L"])
else:
    WX = (0.55 * lam, 1.48 * lam)
if a.xmax is not None:
    WX = (WX[0], a.xmax)
win = (X >= WX[0]) & (X <= WX[1])
say("ANALYSIS WINDOW x %.3f to %.3f m (PROPOSED: schematic from one wavelength below the inlet to 0.1 L above the outlet;"
    " scan 15 cm below the inlet line to 7 cm above the outlet)" % WX)
FL = win & (h > H_WET)   # the wetted floor of the window: plane, percentiles, regions and fit use it (dry walls excluded)
A_ = np.c_[X[FL], Y[FL], np.ones(FL.sum())]
cpl, *_ = np.linalg.lstsq(A_, z[FL], rcond=None)
zp = z - (cpl[0] * X + cpl[1] * Y + cpl[2])
dzpdy, dzpdx = np.gradient(gaussian_filter(zp, 1.0), dx)
say("plane of the bed over the wetted floor of the window: dz/dx %.4f, dz/dy %.4f" % (cpl[0], cpl[1]))

W = win & wet
tr = win & (q > 0)
say("\nFLOW (wet cells in the window: %d of %d; wet area / window length = %.3f m)" % (W.sum(), win.sum(), W.sum() * dx * dx / (WX[1] - WX[0])))
pc = lambda f, m: " ".join("%.3g" % v for v in np.percentile(f[m], [10, 25, 50, 75, 90]))
say("  depth h [mm] p10/25/50/75/90:      ", pc(h * 1e3 / lam, W))
say("  speed |u| [m/s] (lab-equivalent):   ", pc(sp / np.sqrt(lam), W))
say("  Froude:                             ", pc(Fr, W))
say("  Reynolds |u| h / nu (lab-equiv.):   ", pc(Re, W))
say("  flow angle phi [deg]:               ", pc(phi, W), "; |phi|:", pc(np.abs(phi), W))
say("  Shields theta:                      ", pc(theta, W), "; share of wet cells above theta_c: %.3f" % np.mean(theta[W] > TH_C))
for th in (0.1, 0.3, 1.0):
    say("  wetted width (area / length) with h > %.1f mm: %.3f m (lab-equivalent)" % (
        th, np.sum(win & (h > th * 1e-3 * lam)) * dx * dx / (WX[1] - WX[0]) / lam))

say("\nSHEAR STRESS AGAINST THE DEPTH-SLOPE PRODUCT (tau / rho g h S_DS) on wet cells:")
ratio = np.where(W, tau / np.maximum(tau_ds, 1e-30), np.nan)
say("  ratio p10/25/50/75/90: ", pc(ratio, W))
say("  share of wet cells with ratio < 0.5: %.3f; 0.5 to 2: %.3f; > 2: %.3f" % (
    np.mean(ratio[W] < 0.5), np.mean((ratio[W] >= 0.5) & (ratio[W] <= 2)), np.mean(ratio[W] > 2)))
for lo, hi in ((0.1, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 99)):
    m = W & (h >= lo * 1e-3 * lam) & (h < hi * 1e-3 * lam)
    if m.sum() > 10:
        say("  depth %3.1f to %4.1f mm: n %6d, ratio median %.3f (IQR %.3f to %.3f)" % (
            lo, hi, m.sum(), np.median(ratio[m]), *np.percentile(ratio[m], [25, 75])))
say("  load-weighted: sum q(tau) / sum q(tau_DS) over the window = %.3f" % (
    q[win].sum() / np.where(wet, 3.97 * np.sqrt(R * g * D ** 3) * np.clip(tau_ds / (rho * R * g * D) - TH_C, 0, None) ** 1.5, 0)[win].sum()))

# --- bed-load vectors ---
dqdy, dqdx = np.gradient(q, dx)
A_HEL = 7.0
du_dy, du_dx = np.gradient(u, dx)
dv_dy, dv_dx = np.gradient(v, dx)
kap = np.where(sp > 0, (u ** 2 * dv_dx - v ** 2 * du_dy + u * v * (dv_dy - du_dx)) / np.maximum(sp, 1e-30) ** 3, 0.0)
phi_b = phi + np.degrees(np.arctan(A_HEL * h * kap))
say("  streamline curvature kappa [1/m] on wet cells p10/50/90: ", pc(kap, W), "; helical deflection A h kappa [deg] p10/50/90:",
    pc(np.degrees(np.arctan(A_HEL * h * kap)), W))
regions_g = np.full(z.shape, 6, int)
NAMES_G = {0: "lee face", 1: "bar head (stoss)", 2: "margin (flank)", 3: "bar top", 4: "deep thalweg / scour", 5: "thalweg", 6: "other"}
zmed, z70, z10, z30 = np.percentile(zp[FL], [50, 70, 10, 30])
c = regions_g
c[(zp <= z30)] = 5
c[(zp <= z10)] = 4
c[(zp >= z70)] = 3
c[np.abs(dzpdy) >= 0.02] = 2
c[(dzpdx > 0.01) & (zp > zmed)] = 1
c[dzpdx < -0.05] = 0
if bed == "schematic":
    regions_c = bars.region_labels(X, Y, P)

res = {}
for G, mode in ((0.25, "depth-averaged"), (0.88, "depth-averaged"), (0.25, "near-bed (helical)"), (0.88, "near-bed (helical)")):
    l_d = LAMBDA * G
    if mode.startswith("near"):
        ph = np.radians(phi_b)
        s_x, s_y = np.where(sp > 0, np.cos(ph), 1.0), np.where(sp > 0, np.sin(ph), 0.0)
        phi_use = phi_b
    else:
        s_x, s_y = np.where(sp > 0, u / np.maximum(sp, 1e-30), 1.0), np.where(sp > 0, v / np.maximum(sp, 1e-30), 0.0)
        phi_use = phi
    n_x, n_y = -s_y, s_x
    dzdn = dzdx * n_x + dzdy * n_y
    dqdn = dqdx * n_x + dqdy * n_y
    qx = q * s_x - G * q * dzdn * n_x - l_d * dqdn * n_x
    qy = q * s_y - G * q * dzdn * n_y - l_d * dqdn * n_y
    E = -(np.gradient(qx, dx, axis=1) + np.gradient(qy, dx, axis=0))
    Ay = q * s_y
    Gy = -G * q * dzdn * n_y
    Dy = -l_d * dqdn * n_y
    key = (G, mode[:4])
    res[key] = dict(E=E, Ay=Ay, Gy=Gy, Dy=Dy, qx=qx, qy=qy)
    say("\n==== G = %.2f (l_d = %.3f D); transport direction: %s flow ====" % (G, l_d / D, mode))
    M = tr & (np.abs(dzdy) >= 0.02)
    say("MARGIN cells: %d (%.3f of transporting cells in the window); |dz/dy| p25/50/75: %s" % (
        M.sum(), M.sum() / max(tr.sum(), 1), " ".join("%.4f" % v for v in np.percentile(np.abs(dzdy[M]), [25, 50, 75]))))
    phi_up = phi_use * np.sign(dzdy)
    phi_req = np.degrees(np.arcsin(np.clip(G * np.abs(dzdy), 0, 1)))
    say("  needed angle phi_req = asin(G |dz/dy|) [deg] p10/25/50/75/90: ", pc(phi_req, M))
    say("  flow angle up the flank phi_up [deg]       p10/25/50/75/90: ", pc(phi_up, M))
    say("  share of margin with phi_up > 0 (flow climbs, opposing gravity): %.3f; phi_up >= phi_req: %.3f" % (
        np.mean(phi_up[M] > 0), np.mean(phi_up[M] >= phi_req[M])))
    rr = Ay / np.where(np.abs(Gy) > 0, -Gy, np.nan)
    say("  A / (-Gy): p10/25/50/75/90: ", pc(rr, M & np.isfinite(rr)))
    say("  share of margin where advection offsets the gravity term within a factor of two (0.5 <= A/(-Gy) <= 2): %.3f" % (
        np.mean((rr[M] >= 0.5) & (rr[M] <= 2))))
    say("  share where A/(-Gy) > 2 (advection overwhelms gravity, net flux up the flank): %.3f; < 0 (both down the flank): %.3f" % (
        np.mean(rr[M] > 2), np.mean(rr[M] < 0)))
    say("  medians of |A|, |Gy|, |Dy| on margins [m2/s]: %.3g %.3g %.3g; |Gy|/|Dy| median %.0f" % (
        np.median(np.abs(Ay[M])), np.median(np.abs(Gy[M])), np.median(np.abs(Dy[M])),
        np.median(np.abs(Gy[M]) / np.maximum(np.abs(Dy[M]), 1e-30))))
    net = Ay + Gy + Dy
    say("  net cross-stream flux on margins: share directed up the flank (sign of dz/dy): %.3f" % np.mean(np.sign(net[M]) == np.sign(dzdy[M])))
    res[key].update(M=M, phi_up=phi_up, phi_req=phi_req, rr=rr)

    say("EXNER TENDENCY E = -div(q_vec) [m/s solids] by region (generic classifier); window total %.3g m3/s" % (E[win].sum() * dx * dx))
    say("  %-22s %6s %7s %11s %11s %11s %8s" % ("region", "cells", "share", "E median", "E mean", "sum m3/s", "E>0 share"))
    for k, nm in NAMES_G.items():
        m = FL & (c == k)
        if m.sum():
            say("  %-22s %6d %7.3f %11.3g %11.3g %11.3g %8.3f" % (nm, m.sum(), m.sum() / FL.sum(),
                                                               np.median(E[m]), E[m].mean(), E[m].sum() * dx * dx, np.mean(E[m] > 0)))
    if bed == "schematic":
        say("  by construction class (bars.region_labels):")
        for k, nm in bars.NAMES.items():
            m = FL & (regions_c == k)
            if m.sum():
                say("  %-22s %6d %7.3f %11.3g %11.3g %11.3g %8.3f" % (nm, m.sum(), m.sum() / FL.sum(), np.median(E[m]), E[m].mean(),
                                                                   E[m].sum() * dx * dx, np.mean(E[m] > 0)))
    Am = np.c_[np.ones(FL.sum()), zp[FL], dzpdx[FL], dzpdy[FL]]
    co, *_ = np.linalg.lstsq(Am, E[FL], rcond=None)
    pred = Am @ co
    r2 = 1 - np.var(E[FL] - pred) / np.var(E[FL])
    say("  FIT E = a0 + a1 z' + a2 dz'/dx + a3 dz'/dy: a0 %.3g m/s, growth a1 %.3g 1/s, c_x = -a2 = %.3g m/s, c_y = -a3 = %.3g m/s; R2 %.3f" % (
        co[0], co[1], -co[2], -co[3], r2))
    say("  corr(E, z') = %.3f; corr(E, dz'/dx) = %.3f (wetted floor of the window)" % (np.corrcoef(E[FL], zp[FL])[0, 1], np.corrcoef(E[FL], dzpdx[FL])[0, 1]))
    say("  E on the wetted floor p10/25/50/75/90 [m/s]: %s; share E > 0: %.3f" % (pc(E, FL), np.mean(E[FL] > 0)))

if a.save:
    keep = dict(FL=FL, X=X, Y=Y, z=z, zp=zp, h=h, u=u, v=v, phi=phi, tau=tau, tau_ds=tau_ds, theta=theta, q=q, Fr=Fr,
                dzdy=dzdy, region=c, win=win, lam=lam, D=D)
    keep["phi_b"] = phi_b
    keep["kappa"] = kap
    for (G, md) in res:
        for k in ("E", "Ay", "Gy", "Dy", "qx", "qy"):
            keep["%s_G%.2f%s" % (k, G, "" if md == "dept" else "_hel")] = res[(G, md)][k]
    if bed == "schematic":
        keep["region_c"] = regions_c
    np.savez_compressed(os.path.join("derived", tag + "_fields.npz"),
                        **{k: (np.asarray(val, np.float32) if np.asarray(val).dtype.kind == "f" else val) for k, val in keep.items()})
    say("saved derived/%s_fields.npz" % tag)
