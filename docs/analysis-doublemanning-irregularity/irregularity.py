"""How much do irregularities of the floodplain and of the channel bed show in a
stage-discharge record?  (AW, 2026-11-29: "use the data from my double Manning
paper to evaluate the importance of floodplain and channel irregularities".)

DATA.  Minnesota River near Jordan, the example of the doublemanning package
(~/dataanalysis/doublemanning/examples/MinnesotaJordan/MinnesotaJordan.tsv; columns
Discharge [cfs], Stage [ft], converted here; shift-adjusted USGS measurements,
1934 to 2020 by the manuscript, no dates in the file). Channel width 100 m and
slope 1e-4 as in the example's config.yaml. The manuscript's other two records
have 3 and 0 overbank measurements and are not used.

MODELS.  h = stage - z_b.  All have the package's channel term,
Q_ch = b R_h**(5/3) S**0.5 / n, R_h = b h / (b + 2 min(h, h_bank)).
  M0  the package's own function (doublemanning.ManningFit._manning): floodplain
      k_fp (h - h_bank)**P above the bank top, nothing below. Fitted with the
      package's bounds: this must reproduce the manuscript's Table 2.
  F   floodplain with relief: its elevations spread evenly over h_bank +/- s_f, so
      Q_fp = k_fp * mean of (h - z)_+**P over that spread (closed form).
      s_f = 0 is M0.
  C   channel bed with relief: bed elevations spread evenly over z_b +/- s_c; the
      channel term is multiplied by [mean of (h - z)_+**(5/3)] / h**(5/3)
      (wide-channel weighting of the depths). s_c = 0 is M0.
  FC  both.
FITS.  Least squares on Q, as the package does ("absolute"), and on ln Q
("relative"), each from the M0 solution, bounds as the example's (n 0.025 to 0.06,
P 1 to 4, z_b -1 to 1 m, h_bank 4 to 10 m), s_f in [0, 3] m, s_c in [0, 2] m.
For each: parameters; RMSE of Q [m3/s]; rms of ln(Q_obs / Q_model); AIC against M0
for the fit's own objective, n ln(RSS / RSS_M0) + 2 (extra parameters) (negative:
the relief earns its parameter). Spreads: 16th to 84th percentile of 200 bootstrap
resamples of the measurements.
RESIDUALS.  Mean of ln(Q_obs / Q_M0) of the relative M0 fit in bins of stage
about its bank top, with the standard error of that mean.
ROLLOVER, WITH NO MODEL.  (AW: "Look at the data and consider what the rollover,
which I gloss over, may look like.")  In windows of stage 0.6 m wide stepped by
0.3 m: the slope of ln Q against stage by least squares, d ln Q / d stage [1/m],
with its standard error; beside it the same slope of the fitted M0 and FC curves
(relative fits) at the window's center. A rectangular channel alone has a slope
that falls with stage (as (5/3) / h); the floodplain coming in makes it rise.
Figure: rollover.png.
"""
import sys
import numpy as np
from scipy.optimize import least_squares, curve_fit
sys.path.insert(0, '/home/awickert/dataanalysis/doublemanning')
# the package imports sklearn for one function that is not used here, and sklearn
# does not load in this Python (binary mismatch with numpy): give it a stand-in
import types
_sk = types.ModuleType("sklearn"); _skm = types.ModuleType("sklearn.metrics")
_skm.mean_squared_error = lambda a, b, **k: float(np.mean((np.asarray(a) - np.asarray(b)) ** 2))
_sk.metrics = _skm; sys.modules.setdefault("sklearn", _sk); sys.modules.setdefault("sklearn.metrics", _skm)
from doublemanning.ManningFit import _manning

FILE = '/home/awickert/dataanalysis/doublemanning/examples/MinnesotaJordan/MinnesotaJordan.tsv'
b, S = 100.0, 1e-4
d = np.genfromtxt(FILE, delimiter='\t', names=True)
Q, z = d['Discharge'] * 0.3048 ** 3, d['Stage'] * 0.3048
keep = np.isfinite(Q) & np.isfinite(z) & (Q > 0)
print(__doc__)
print("measurements: %d read, %d kept (finite, Q > 0); stage %.2f to %.2f m; Q %.1f to %.1f m3/s; mean Q %.1f m3/s" % (
    Q.size, keep.sum(), z[keep].min(), z[keep].max(), Q[keep].min(), Q[keep].max(), Q[keep].mean()))
Q, z = Q[keep], z[keep]
N = Q.size


def spread_mean(x, s, p):
    """Mean of (x - u)_+**p over u spread evenly on [-s, s]."""
    s = max(s, 1e-9)
    return (np.maximum(x + s, 0) ** (p + 1) - np.maximum(x - s, 0) ** (p + 1)) / ((p + 1) * 2 * s)


def model(z, n, k, P, zb, hb, sf=0.0, sc=0.0):
    h = z - zb
    Rh = h * b / (2 * np.minimum(h, hb) + b)
    Qch = np.sign(Rh) * b * np.abs(Rh) ** (5 / 3.) * S ** 0.5 / n
    if sc > 0:
        hp = np.maximum(h, 1e-6)
        Qch = b * (np.maximum(Rh, 0) / hp) ** (5 / 3.) * S ** 0.5 / n * spread_mean(h, sc, 5 / 3.)
    if sf > 0:
        Qfp = k * spread_mean(h - hb, sf, P)
    else:
        Qfp = k * np.maximum(h - hb, 0) ** P
    return Qch + Qfp


lo0, hi0 = [0.025, 0, 1, -1, 4], [0.06, np.inf, 4, 1, 10]
# M0 with the package's own function and the package's own call
f = lambda zz, n, k, P, zb, hb: _manning(zz, n, k, P, zb, hb, channelwidth=b, slope=S, use_Rh=True)
p_pkg, _ = curve_fit(f, z, Q, bounds=(lo0, hi0))
rm = lambda q: float(np.sqrt(np.mean((Q - q) ** 2)))
print("\nM0 by the package's function and curve_fit: n %.4f, k_fp %.1f, P_fp %.3f, z_b %.3f m, h_bank %.3f m; RMSE %.2f m3/s; RMSE / mean Q %.3f" % (
    *p_pkg, rm(f(z, *p_pkg)), rm(f(z, *p_pkg)) / Q.mean()))
print("   manuscript, Table 2 (Jordan): n 0.034, k_fp 138, P_fp 1.62, z_b 0.47 m, h_bank 5.8 m; RMSE 44.6 m3/s; RMSE / mean Q 0.30")
print("   this file's model() at those parameters against the package's function: largest difference %.2e m3/s" % np.abs(model(z, *p_pkg) - f(z, *p_pkg)).max())

MODELS = {"M0": (), "F": ("sf",), "C": ("sc",), "FC": ("sf", "sc")}
EXTRA = {"sf": (0.3, 0.0, 3.0), "sc": (0.3, 0.0, 2.0)}


def fit(kind, names, zz, QQ, start):
    p0 = list(start) + [EXTRA[k][0] for k in names]
    lo = lo0 + [1e-6 for k in names]; hi = hi0 + [EXTRA[k][2] for k in names]
    hi[1] = 1e5

    def res(p):
        q = model(zz, *p[:5], **dict(zip(names, p[5:])))
        if kind == "absolute":
            return q - QQ
        return np.log(np.maximum(q, 1e-9)) - np.log(QQ)
    best = None
    for scale in (1.0, 0.3, 3.0):           # a few starts for the spreads
        p = np.array(p0); p[5:] *= scale
        p = np.clip(p, np.array(lo) * 1.0000001 + 1e-12, np.array(hi) * 0.999999)
        r = least_squares(res, p, bounds=(lo, hi), x_scale=np.maximum(np.abs(p), 1e-3))
        if best is None or r.cost < best.cost:
            best = r
    return best.x, 2 * best.cost


out = {}
for kind in ("absolute", "relative"):
    print("\n== fits on %s ==" % ("Q (absolute, as the package)" if kind == "absolute" else "ln Q (relative)"))
    print("model: n, k_fp, P_fp, z_b [m], h_bank [m], s_f [m], s_c [m] | RMSE [m3/s] | rms ln ratio | AIC against M0 | spreads over h_bank")
    base = fit(kind, (), z, Q, p_pkg)
    for name, names in MODELS.items():
        p, rss = fit(kind, names, z, Q, base[0])
        ex = dict(zip(names, p[5:]))
        q = model(z, *p[:5], **ex)
        aic = N * np.log(rss / base[1]) + 2 * len(names)
        out[kind, name] = (p, names)
        print("  %-3s %.4f %7.1f %.3f %+.3f %.3f  %s %s | %7.2f | %.4f | %+8.1f | %s" % (
            name, *p[:5], "%.3f" % ex["sf"] if "sf" in ex else "  -  ", "%.3f" % ex["sc"] if "sc" in ex else "  -  ",
            rm(q), np.sqrt(np.mean(np.log(Q / np.maximum(q, 1e-9)) ** 2)), aic,
            ", ".join("%s/h_bank %.3f" % (k, v / p[4]) for k, v in ex.items())))
    # bootstrap of FC
    rng = np.random.default_rng(1); boot = []
    p_fc = out[kind, "FC"][0]
    for _ in range(200):
        i = rng.integers(0, N, N)
        pb, _ = fit(kind, ("sf", "sc"), z[i], Q[i], p_fc[:5])
        boot.append(pb)
    boot = np.array(boot)
    pc = lambda j: tuple(np.percentile(boot[:, j], [16, 50, 84]))
    print("  FC, 200 bootstrap resamples (16th, 50th, 84th percentile): s_f %.3f %.3f %.3f m; s_c %.3f %.3f %.3f m; h_bank %.3f %.3f %.3f m; P_fp %.3f %.3f %.3f" % (
        pc(5) + pc(6) + pc(4) + pc(2)))
    print("  FC: share of resamples with s_f below 0.01 m: %.2f; with s_c below 0.01 m: %.2f" % (
        (boot[:, 5] < 0.01).mean(), (boot[:, 6] < 0.01).mean()))

p0r = out["relative", "M0"][0]
r = np.log(Q / model(z, *p0r))
x = (z - p0r[3]) - p0r[4]
print("\nresiduals of the relative M0 fit about its bank top (h_bank %.3f m): stage relative to the bank top [m], measurements, mean ln(Q_obs / Q_M0), its standard error" % p0r[4])
for a, c in ((-6, -4), (-4, -3), (-3, -2), (-2, -1.5), (-1.5, -1), (-1, -0.5), (-0.5, -0.25), (-0.25, 0), (0, 0.25), (0.25, 0.5), (0.5, 1), (1, 1.5), (1.5, 2.5), (2.5, 6)):
    m = (x >= a) & (x < c)
    if m.sum() >= 3:
        print("  %+5.2f to %+5.2f: %4d  %+.4f  %.4f" % (a, c, m.sum(), r[m].mean(), r[m].std(ddof=1) / np.sqrt(m.sum())))
print("measurements above the bank top of the relative M0 fit: %d of %d" % ((x > 0).sum(), N))

print("\nrollover with no model: window center (stage [m]; relative to the M0 bank top [m]), measurements, d ln Q / d stage [1/m] of the data, its standard error, of M0, of FC")
pM0 = out["relative", "M0"][0]; pFC, nFC = out["relative", "FC"]
fM0 = lambda zz: model(zz, *pM0)
fFC = lambda zz: model(zz, *pFC[:5], **dict(zip(nFC, pFC[5:])))
dl = lambda fn, zc: (np.log(fn(zc + 1e-4)) - np.log(fn(zc - 1e-4))) / 2e-4
roll = []
for zc in np.arange(1.2, z.max(), 0.3):
    m = np.abs(z - zc) < 0.3
    if m.sum() < 8: continue
    A = np.vstack([z[m] - zc, np.ones(m.sum())]).T
    co, rs, _, _ = np.linalg.lstsq(A, np.log(Q[m]), rcond=None)
    se = np.sqrt(rs[0] / (m.sum() - 2) / np.sum((z[m] - zc) ** 2)) if rs.size else np.nan
    roll.append((zc, m.sum(), co[0], se, dl(fM0, zc), dl(fFC, zc)))
    print("  %.2f  %+.2f  %4d  %.3f  %.3f  %.3f  %.3f" % (zc, zc - pM0[3] - pM0[4], m.sum(), co[0], se, dl(fM0, zc), dl(fFC, zc)))
roll = np.array(roll)
lowm = (roll[:, 0] > 4.0) & (roll[:, 0] < 6.0); upm = (roll[:, 0] > 6.3) & (roll[:, 0] < 8.3)
wm = lambda m: (np.sum(roll[m, 2] / roll[m, 3] ** 2) / np.sum(1 / roll[m, 3] ** 2), np.sqrt(1 / np.sum(1 / roll[m, 3] ** 2)))
print("weighted mean slope of the data, windows centered 4.2 to 5.7 m (below the bank top): %.3f +/- %.3f per m; 6.6 to 8.1 m (above it): %.3f +/- %.3f per m (windows overlap by half, so the errors are understated)" % (wm(lowm) + wm(upm)))
print("M0's slope jumps at its bank top (stage %.2f m): %.3f per m just below, %.3f per m 0.05 m above" % (
    pM0[3] + pM0[4], dl(fM0, pM0[3] + pM0[4] - 1e-3), dl(fM0, pM0[3] + pM0[4] + 0.05)))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C1, C2, C3, INK, MUTED, SURF = "#2a78d6", "#eb6834", "#1baf7a", "#1a1a19", "#6b6a63", "#fcfcfb"
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), facecolor=SURF)
zz = np.linspace(z.min(), z.max(), 600)
a = ax[0]; a.set_facecolor(SURF)
a.plot(Q, z, ".", ms=3, color=MUTED, alpha=0.45, label="measurements (%d)" % N)
a.plot(fM0(zz), zz, "-", lw=2, color=C1, label="sharp bank top (M0)")
a.plot(fFC(zz), zz, "-", lw=2, color=C2, label="floodplain and bed relief (FC)")
a.axhline(pM0[3] + pM0[4], color=C1, lw=0.8, ls=":"); a.set_xscale("log")
a.set_xlabel("Discharge [m$^3$ s$^{-1}$]"); a.set_ylabel("Stage [m]"); a.legend(frameon=False, fontsize=9)
a.set_title("Minnesota River near Jordan: rating data and two fits", fontsize=10, color=INK, loc="left")
a = ax[1]; a.set_facecolor(SURF)
a.errorbar(roll[:, 0], roll[:, 2], yerr=roll[:, 3], fmt="o", ms=4, color=MUTED, elinewidth=1, capsize=0, label="data, 0.6-m windows (1 s.e.)")
a.plot(zz[zz > 1.2], dl(fM0, zz[zz > 1.2]), "-", lw=2, color=C1, label="sharp bank top (M0)")
a.plot(zz[zz > 1.2], dl(fFC, zz[zz > 1.2]), "-", lw=2, color=C2, label="floodplain and bed relief (FC)")
a.set_xlabel("Stage [m]"); a.set_ylabel("d ln Q / d stage [m$^{-1}$]"); a.set_ylim(0, 1.2); a.legend(frameon=False, fontsize=9)
a.set_title("The rollover: how fast discharge grows with stage", fontsize=10, color=INK, loc="left")
for a in ax:
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
    a.grid(True, color="#e6e5e0", lw=0.6); a.tick_params(colors=INK, labelsize=9)
fig.tight_layout(); fig.savefig("rollover.png", dpi=140)
print("figure written: rollover.png")
