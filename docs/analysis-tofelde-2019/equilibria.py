"""Tofelde et al. (2019) flume equilibria against GRLP's equilibrium relation.

Inputs (roles)
  supplement_all_runs.csv  MEASURED: inlet/outlet bed height, slope (authors'),
                           Qs,out every 10 min, all 7 runs (parse_supplement.py)
  fig6_widths_10min.csv    READ FROM FIGURE 6: wetted width, 10-min bins
                           (digitize_fig6_widths.py); no width for Ctrl_1
  SmallFlume (constants below, from SmallFlume_JuanLouis_1.ods, sheet "Run"):
                           a separate fixed-width (1.905 cm) flume, Qw = 12.02 mL/s

Every printed block states its definitions. Run: python equilibria.py > equilibria.out
"""
import os
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda *a, **k: print(*a, **k)

# ---------------------------------------------------------------- constants
# GRLP basic_constants (grlp.py l. 154-161); W&S 2019 Eqs. 3-19
rho_s, rho, g = 2650., 1000., 9.805
R = (rho_s - rho) / rho
eps, tau_c_grlp, phi, lambda_p = 0.2, 0.0495, 3.97, 0.35
k_qs = phi * R**.5 * g**.5 * eps**1.5 * tau_c_grlp**1.5
k_b = 0.17 * g**-.5 * R**(-5/3) * (1 + eps)**(-5/3) * tau_c_grlp**(-5/3)
k_Qs = k_b * k_qs
# flume
D = 144e-6          # m, mean grain size (paper p. 611)
L_flume = 4.0       # m, slope = (inlet - outlet)/400 cm (checked in NOTES.md)
nu = 1.0e-6         # m2/s, water at ~20 C (ASSUMED: temperature not reported)
sigma = 0.072       # N/m, surface tension of clean water (ASSUMED; dye may lower it)
kappa = 0.41
# Ferguson & Church (2004) settling velocity, C1 = 18, C2 = 1.0 ("intermediate",
# natural grains, sieve diameter; their p. 934)
C1, C2 = 18., 1.0
w_s = R * g * D**2 / (C1 * nu + (0.75 * C2 * R * g * D**3)**.5)
Rep = (R * g * D)**.5 * D / nu
Dstar = D * (R * g / nu**2)**(1/3)
# critical Shields stress for this sand: Soulsby & Whitehouse (1997) form
# (FROM MEMORY, UNVERIFIED here) and Brownlie (1981) fit (FROM MEMORY, UNVERIFIED)
tc_SW = 0.30 / (1 + 1.2 * Dstar) + 0.055 * (1 - np.exp(-0.020 * Dstar))
tc_Br = 0.22 * Rep**-0.6 + 0.06 * 10**(-7.7 * Rep**-0.6)

mLs = 1e-6  # mL/s -> m3/s


def solid(Qs_bulk_mLs):
    """Bulk (incl. pores) hopper volume flux -> solid volume flux [m3/s]."""
    return Qs_bulk_mLs * mLs * (1 - lambda_p)


# ---------------------------------------------------------------- data
def load():
    d = {}
    for l in open(os.path.join(HERE, "supplement_all_runs.csv")):
        if l.startswith("#") or l.startswith("run,"):
            continue
        r, t, zi, zo, S, q = l.strip().split(",")
        d.setdefault(r, []).append((float(t), float(zi) if zi else np.nan,
                                    float(zo) if zo else np.nan,
                                    float(S) if S else np.nan,
                                    float(q) if q else np.nan))
    d = {k: np.array(v) for k, v in d.items()}
    W = {}
    lines = [l for l in open(os.path.join(HERE, "fig6_widths_10min.csv")) if not l.startswith("#")]
    hdr = lines[0].strip().split(",")
    arr = np.array([[float(x) for x in l.strip().split(",")] for l in lines[1:]])
    for i, h in enumerate(hdr[1:], 1):
        W[h] = np.column_stack([arr[:, 0], arr[:, i]])
    return d, W


# phases: run, label, t_start, t_end, Qw [mL/s], Qs,in [mL/s bulk] (supplement settings)
PHASES = [
    ("Ctrl_1", "ref (whole run)", 0, 690, 94.6, 1.29),
    ("Ctrl_2", "ref (whole run)", 0, 690, 94.6, 1.29),
    ("IQw", "spin-up ref", 0, 240, 94.6, 1.29),
    ("IQw", "Qw x2", 240, 540, 189.2, 1.29),
    ("DQw_IQw", "spin-up ref", 0, 240, 94.6, 1.29),
    ("DQw_IQw", "Qw /2", 240, 480, 47.2, 1.29),
    ("DQw_IQw", "back to ref", 480, 690, 94.6, 1.29),
    ("DQs", "spin-up ref", 0, 240, 94.6, 1.29),
    ("DQs", "Qs,in /5.9", 240, 600, 94.6, 0.22),
    ("IQs_DQs", "spin-up ref", 0, 240, 94.6, 1.29),
    ("IQs_DQs", "Qs,in x2", 240, 480, 94.6, 2.6),
    ("IQs_DQs", "back to ref", 480, 720, 94.6, 1.29),
    ("BLF", "high base level", 0, 240, 94.6, 1.29),
    ("BLF", "after base-level fall", 240, 480, 94.6, 1.29),
]
WIN = 60.      # min, the averaging window at the end of each phase (proposal)
TOL = 0.002    # m/m, steady if |mean(last WIN) - mean(previous WIN)| <= TOL (proposal)


def window(arr, lo, hi, col):
    m = (arr[:, 0] > lo) & (arr[:, 0] <= hi) & np.isfinite(arr[:, col])
    return arr[m, col]


def expfit(t, S, t0):
    f = lambda tt, Sinf, A, T: Sinf + A * np.exp(-(tt - t0) / T)
    p0 = (S[-3:].mean(), S[0] - S[-3:].mean(), 60.)
    p, C = curve_fit(f, t, S, p0=p0, maxfev=20000)
    return p, np.sqrt(np.diag(C))


def grlp_S(Qs_bulk, Qw):
    return (solid(Qs_bulk) / (k_Qs * Qw * mLs))**(6/7)


def main():
    d, W = load()
    P("=" * 100)
    P("1. GRLP CONSTANTS (grlp.py basic_constants, bedload_lumped_constants; W&S 2019 Eqs. 8, 16, 19)")
    P(f"   rho_s={rho_s}, rho={rho}, g={g}, R={R:.3f}, eps={eps}, tau_c*={tau_c_grlp}, phi={phi}, lambda_p={lambda_p}")
    P(f"   k_qs = {k_qs:.4f}  (W&S print 0.0157)   k_b = {k_b:.3f}  (W&S print 2.61)   k_Qs = {k_Qs:.4f}  (W&S print 0.041)")
    P("   Q_s = k_Qs I Q S^(7/6);  S_eq = (Q_s/(k_Qs I Q))^(6/7);  b = k_b Q S^(7/6) D^-1.5;  h = R (1+eps) tau_c* D / S;  I = 1")
    P(f"   Flume: D = {D*1e6:.0f} um (paper p. 611); Qs,in is BULK (incl. pores, summary_runs.docx); GRLP uses solids = bulk x (1-lambda_p) = x{1-lambda_p}")

    P("=" * 100)
    P("2. PHASE-END STATES. Definitions:")
    P(f"   window = last {WIN:.0f} min of the phase (t_end-{WIN:.0f}, t_end]; prev = the {WIN:.0f} min before it.")
    P("   S = authors' slope (inlet-outlet)/4 m, MEASURED; mean (sd, n). Qs,out MEASURED (10-s grab, bulk), mean of window.")
    P("   b = wetted width READ FROM FIG. 6, mean of the 10-min bins in the window. Ctrl_1: no width (no photos).")
    P(f"   PROPOSED steady-state criterion: |S(window) - S(prev)| <= {TOL} (about 3 % of S, twice the authors' 0.001 rounding).")
    P(f"   trend = least-squares dS/dt over the window, per 100 min.")
    P(f"{'run':8s} {'phase':22s} {'t':>9s} {'Qw':>6s} {'Qs,in':>5s} {'S':>20s} {'S prev':>7s} {'dS':>7s} {'trend':>8s} {'steady':>6s} {'Qs,out':>7s} {'out/in':>6s} {'b [cm]':>12s}")
    rows = []
    for run, lab, t0, t1, Qw, Qs in PHASES:
        a = d[run]
        Sw = window(a, t1 - WIN, t1, 3)
        Sp = window(a, t1 - 2 * WIN, t1 - WIN, 3)
        tw = a[(a[:, 0] > t1 - WIN) & (a[:, 0] <= t1) & np.isfinite(a[:, 3]), 0]
        tr = np.polyfit(tw, Sw, 1)[0] * 100 if len(Sw) > 2 else np.nan
        qo = window(a, t1 - WIN, t1, 4)
        if run in W:
            w = W[run]; mw = (w[:, 0] > t1 - WIN) & (w[:, 0] <= t1) & np.isfinite(w[:, 1])
            bw = w[mw, 1]
        else:
            bw = np.array([])
        dS = Sw.mean() - Sp.mean()
        steady = abs(dS) <= TOL
        r = dict(run=run, lab=lab, t0=t0, t1=t1, Qw=Qw, Qs=Qs, S=Sw.mean(), Ssd=Sw.std(ddof=1),
                 n=len(Sw), Sprev=Sp.mean(), dS=dS, trend=tr, steady=steady,
                 qo=qo.mean() if qo.size else np.nan, nqo=qo.size,
                 b=bw.mean() / 100 if bw.size else np.nan, bsd=bw.std(ddof=1) / 100 if bw.size > 1 else np.nan)
        rows.append(r)
        bstr = f"{r['b']*100:5.1f} ({r['bsd']*100:4.1f})" if np.isfinite(r['b']) else "      -     "
        P(f"{run:8s} {lab:22s} {t0:3d}-{t1:3d} {Qw:6.1f} {Qs:5.2f} {r['S']:.4f} ({r['Ssd']:.4f},{r['n']:2d}) {r['Sprev']:.4f} {dS:+.4f} {tr:+.5f} {'yes' if steady else 'NO':>6s} {r['qo']:7.2f} {r['qo']/Qs:6.2f} {bstr}")

    P("-" * 100)
    P("   Exponential approach to a new state after each step (fit S(t) = S_inf + A exp(-(t - t_switch)/T),")
    P("   all samples after the switch, unweighted least squares; +- = 1 s.e. from the covariance):")
    asym = {}
    for run, lab, t0, t1, Qw, Qs in PHASES:
        if t0 == 0 or run == "BLF":
            continue
        a = d[run]; m = (a[:, 0] > t0) & (a[:, 0] <= t1) & np.isfinite(a[:, 3])
        try:
            p, e = expfit(a[m, 0], a[m, 3], t0)
            asym[(run, lab)] = (p[0], e[0])
            P(f"   {run:8s} {lab:12s}: S_inf = {p[0]:.4f} +- {e[0]:.4f}; T = {p[2]:6.1f} +- {e[2]:6.1f} min; last sample t = {a[m,0][-1]:.0f} min (n = {m.sum()})")
        except Exception as ex:
            P(f"   {run:8s} {lab:12s}: fit failed ({ex})")

    P("=" * 100)
    P("3a. ABSOLUTE COMPARISON WITH GRLP (D = 144 um, I = 1, Qs solids = bulk x 0.65)")
    P("   S_GRLP = equilibrium slope; b, h at S_GRLP;  b_at_Smeas = GRLP threshold width at the MEASURED slope;")
    P("   mult = k_Qs multiplier that would make the measured S the GRLP equilibrium = Q_s/(k_Qs Q S^(7/6)).")
    P(f"{'run':8s} {'phase':22s} {'S meas':>7s} {'S_GRLP':>7s} {'ratio':>6s} {'b_GRLP[m]':>9s} {'h_GRLP[mm]':>10s} {'b@Smeas[m]':>10s} {'b meas[m]':>9s} {'h@Smeas[mm]':>11s} {'mult':>6s}")
    for r in rows:
        Sg = grlp_S(r['Qs'], r['Qw'])
        bg = k_b * r['Qw'] * mLs * Sg**(7/6) / D**1.5
        hg = R * (1 + eps) * tau_c_grlp * D / Sg
        bm = k_b * r['Qw'] * mLs * r['S']**(7/6) / D**1.5
        hm = R * (1 + eps) * tau_c_grlp * D / r['S']
        mult = solid(r['Qs']) / (k_Qs * r['Qw'] * mLs * r['S']**(7/6))
        r['mult'] = mult; r['Sg'] = Sg
        P(f"{r['run']:8s} {r['lab']:22s} {r['S']:7.4f} {Sg:7.4f} {r['S']/Sg:6.3f} {bg:9.2f} {hg*1e3:10.3f} {bm:10.2f} {r['b']:9.2f} {hm*1e3:11.3f} {mult:6.2f}")

    P("=" * 100)
    P("3b. RELATIVE COMPARISON (coefficient-free). Steady phases only (criterion above), BLF 'high base level' excluded")
    P("    (different outlet elevation). Model: ln S = c + alpha ln Qs,in + beta ln Qw. GRLP: alpha = +6/7 = 0.857, beta = -6/7.")
    st = [r for r in rows if r['steady'] and r['lab'] != "high base level"]
    P(f"   steady phases used (n = {len(st)}): " + "; ".join(f"{r['run']} {r['lab']}" for r in st))
    X = np.column_stack([np.ones(len(st)), np.log([r['Qs'] for r in st]), np.log([r['Qw'] for r in st])])
    y = np.log([r['S'] for r in st])
    coef, res, rk, sv = np.linalg.lstsq(X, y, rcond=None)
    dof = len(y) - 3
    s2 = ((y - X @ coef)**2).sum() / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    P(f"   pooled: alpha = {coef[1]:.3f} +- {se[1]:.3f}, beta = {coef[2]:.3f} +- {se[2]:.3f} (1 s.e., n = {len(y)}, dof = {dof})")
    nQs = sum(1 for r in st if r['Qs'] != 1.29); nQw = sum(1 for r in st if r['Qw'] != 94.6)
    P(f"   leverage: {nQs} phase(s) with Qs,in != 1.29 (each from ONE unrepeated run); {nQw} phase(s) with Qw != 94.6 (each ONE run);")
    P(f"   the other {len(st)-nQs-nQw} points are reference-condition replicates that fix the intercept.")
    ref = [r for r in st if r['Qs'] == 1.29 and r['Qw'] == 94.6]
    Sref = np.array([r['S'] for r in ref])
    P(f"   reference-condition steady slopes: mean {Sref.mean():.4f}, sd {Sref.std(ddof=1):.4f}, n = {len(Sref)}: "
      + ", ".join(f"{r['S']:.4f}" for r in ref))
    P("   Within-run step exponents (each = ln(S_after/S_before)/ln(forcing ratio); S_before = that run's spin-up window):")
    pairs = [("IQw", "Qw x2", "Qw"), ("DQw_IQw", "Qw /2", "Qw"), ("DQs", "Qs,in /5.9", "Qs"), ("IQs_DQs", "Qs,in x2", "Qs")]
    for run, lab, which in pairs:
        before = [r for r in rows if r['run'] == run and r['lab'] == "spin-up ref"][0]
        after = [r for r in rows if r['run'] == run and r['lab'] == lab][0]
        fr = after[which] / before[which]
        e1 = np.log(after['S'] / before['S']) / np.log(fr)
        e2 = np.log(after['S'] / Sref.mean()) / np.log(fr)
        Sa, Se = asym.get((run, lab), (np.nan, np.nan))
        e3 = np.log(Sa / Sref.mean()) / np.log(fr)
        e3lo = np.log((Sa - Se) / Sref.mean()) / np.log(fr); e3hi = np.log((Sa + Se) / Sref.mean()) / np.log(fr)
        P(f"   {run:8s} {lab:11s} ({which} x{fr:.3f}): vs own spin-up {e1:+.3f}; vs mean ref {e2:+.3f}; "
          f"S_inf vs mean ref {e3:+.3f} [{min(e3lo,e3hi):+.3f}, {max(e3lo,e3hi):+.3f}]  (GRLP {'+' if which=='Qs' else '-'}0.857)")
    alpha, beta = coef[1], coef[2]
    P(f"   Implied transport law Qs = K Qw^a S^n from the pooled fit: n = 1/alpha = {1/alpha:.1f}, a = -beta/alpha = {-beta/alpha:.1f}")
    P("   (GRLP: n = 7/6 = 1.17, a = 1). NB: n is large because alpha is small and poorly constrained.")

    P("-" * 100)
    P("   WIDTH (read from figure) at the phase ends. GRLP at equilibrium: b = Q_s/(k_qs D^1.5), i.e. b ~ Qs^1 Qw^0.")
    P("   Model: ln b = c + a_s ln Qs,in + a_w ln Qw, steady phases with a width (Ctrl_1 has none).")
    sb = [r for r in st if np.isfinite(r['b'])]
    Xb = np.column_stack([np.ones(len(sb)), np.log([r['Qs'] for r in sb]), np.log([r['Qw'] for r in sb])])
    yb = np.log([r['b'] for r in sb])
    cb = np.linalg.lstsq(Xb, yb, rcond=None)[0]
    s2b = ((yb - Xb @ cb)**2).sum() / (len(yb) - 3)
    seb = np.sqrt(np.diag(s2b * np.linalg.inv(Xb.T @ Xb)))
    P(f"   a_s = {cb[1]:.3f} +- {seb[1]:.3f}, a_w = {cb[2]:.3f} +- {seb[2]:.3f} (n = {len(yb)}).  GRLP: a_s = 1, a_w = 0.")
    P("   GRLP width-slope link b ~ Q S^(7/6): measured b / (Q S^(7/6)) (should be constant, = k_b/D^1.5 = "
      f"{k_b/D**1.5:.3g} m^-1 x m3/s):")
    for r in sb:
        P(f"     {r['run']:8s} {r['lab']:22s} b/(Q S^7/6) = {r['b']/(r['Qw']*mLs*r['S']**(7/6)):9.3g}   b = {r['b']*100:5.1f} cm")

    P("=" * 100)
    P("3c. SEDIMENT BUDGET: Qs,out / Qs,in at the phase ends (both bulk mL/s). Mean over all steady phases with Qs,out:")
    so = [r for r in st if np.isfinite(r['qo'])]
    P("   " + "; ".join(f"{r['run']} {r['lab']}: {r['qo']/r['Qs']:.2f}" for r in so))
    P("   Fit with the OUTPUT flux as the load: ln S = c + alpha' ln Qs,out + beta' ln Qw (steady phases):")
    Xo = np.column_stack([np.ones(len(so)), np.log([r['qo'] for r in so]), np.log([r['Qw'] for r in so])])
    yo = np.log([r['S'] for r in so])
    co = np.linalg.lstsq(Xo, yo, rcond=None)[0]
    s2o = ((yo - Xo @ co)**2).sum() / (len(yo) - 3)
    seo = np.sqrt(np.diag(s2o * np.linalg.inv(Xo.T @ Xo)))
    P(f"   alpha' = {co[1]:.3f} +- {seo[1]:.3f}, beta' = {co[2]:.3f} +- {seo[2]:.3f} (n = {len(yo)})")

    P("=" * 100)
    P("4. GOVERNING NUMBERS at the phase ends (steady or not). Depth is NOT MEASURED; it is estimated two ways from")
    P("   q = Qw/b (b = wetted width read from Fig. 6; Ctrl_1 uses Ctrl_2's) and the measured S:")
    P("   h_lam: laminar sheet flow q = g S h^3/(3 nu);  h_turb: GRLP's own Manning-Strickler, q = 5.9 g^1/2 h^5/3 S^1/2 D^-1/6.")
    P("   Re = q/nu (needs no depth; laminar-turbulent transition ~500 in open channels: Lajeunesse et al. 2010 Sect. 3.2, VERIFIED in local PDF).")
    P("   tau* = h S/(R D); stage = tau*/tau_c*; Fr = u/sqrt(g h); u* = sqrt(g h S); P = w_s/(kappa u*); Re* = u* D/nu; We = rho u^2 h/sigma.")
    P(f"   Grain: D = {D*1e6:.0f} um, w_s = {w_s*100:.2f} cm/s (Ferguson & Church 2004, C1 = 18, C2 = 1.0), Re_p = sqrt(RgD) D/nu = {Rep:.2f}, D* = {Dstar:.2f}")
    P(f"   tau_c* for this sand: Soulsby-Whitehouse {tc_SW:.3f}, Brownlie {tc_Br:.3f} (both formulas FROM MEMORY, UNVERIFIED); GRLP uses {tau_c_grlp}.")
    P(f"   GRLP threshold-channel depth at S = 0.07: h = R(1+eps)tau_c* D/S = {R*(1+eps)*tau_c_grlp*D/0.07*1e3:.3f} mm = {R*(1+eps)*tau_c_grlp/0.07:.2f} D")
    P(f"{'run':8s} {'phase':22s} {'q[cm2/s]':>8s} {'Re':>6s} | {'h_lam':>5s} {'h/D':>5s} {'tau*':>5s} {'stg':>5s} {'Fr':>5s} {'P':>5s} {'Re*':>5s} {'We':>5s} | {'h_trb':>5s} {'h/D':>5s} {'tau*':>5s} {'stg':>5s} {'Fr':>5s} {'P':>5s} {'We':>5s}")
    bC2 = [r for r in rows if r['run'] == 'Ctrl_2'][0]['b']
    for r in rows:
        b = r['b'] if np.isfinite(r['b']) else bC2
        q = r['Qw'] * mLs / b; S = r['S']
        out = []
        for h in ((3 * nu * q / (g * S))**(1/3), (q * D**(1/6) / (5.9 * g**.5 * S**.5))**(3/5)):
            u = q / h; ts = h * S / (R * D); us = (g * h * S)**.5
            out.append((h * 1e3, h / D, ts, ts / tc_SW, u / (g * h)**.5, w_s / (kappa * us), us * D / nu, rho * u**2 * h / sigma))
        a, t = out
        P(f"{r['run']:8s} {r['lab']:22s} {q*1e4:8.2f} {q/nu:6.0f} | {a[0]:5.2f} {a[1]:5.1f} {a[2]:5.2f} {a[3]:5.1f} {a[4]:5.2f} {a[5]:5.2f} {a[6]:5.2f} {a[7]:5.2f} | "
          f"{t[0]:5.2f} {t[1]:5.1f} {t[2]:5.2f} {t[3]:5.1f} {t[4]:5.2f} {t[5]:5.2f} {t[7]:5.2f}")
    P("   (h in mm; stage uses the Soulsby-Whitehouse tau_c*; Re* for the turbulent depth is omitted: same order.)")

    P("=" * 100)
    P("5. PER-WIDTH TRANSPORT LAW from the steady phases: ln(qs) = c + m ln(q) + n ln(S), q = Qw/b, qs = Qs,in(solid)/b,")
    P("   b = wetted width (figure). Compare: GRLP threshold qs = const (m = n = 0 at fixed D); MPM far above threshold")
    P("   with Manning-Strickler: m = 0.9, n = 1.05; Engelund-Hansen + Manning (FluvTree sand fixed width): m = 1.7, n = 1.65;")
    P("   laminar flow + qs ~ tau*^2 (far above threshold): m = 2/3, n = 4/3.")
    Xq = np.column_stack([np.ones(len(sb)), np.log([r['Qw'] * mLs / r['b'] for r in sb]), np.log([r['S'] for r in sb])])
    yq = np.log([solid(r['Qs']) / r['b'] for r in sb])
    cq = np.linalg.lstsq(Xq, yq, rcond=None)[0]
    s2q = ((yq - Xq @ cq)**2).sum() / max(len(yq) - 3, 1)
    seq = np.sqrt(np.diag(s2q * np.linalg.inv(Xq.T @ Xq)))
    P(f"   m = {cq[1]:.2f} +- {seq[1]:.2f}, n = {cq[2]:.2f} +- {seq[2]:.2f} (n_points = {len(yq)}, dof = {len(yq)-3})")
    for r in sb:
        P(f"     {r['run']:8s} {r['lab']:22s} q = {r['Qw']*mLs/r['b']*1e4:5.2f} cm2/s  qs(solid) = {solid(r['Qs'])/r['b']*1e6:6.3f} mm2/s  S = {r['S']:.4f}")

    P("=" * 100)
    P("6. FIXED-WIDTH CONTROL: SmallFlume_JuanLouis_1.ods (sheet 'Run'), b = 1.905 cm, Qw = 12.02 mL/s, slope over 86.04 cm.")
    P("   Final slopes per Qs,in step (last row of each step in the sheet). Grain size NOT RECORDED (sheet: 'guessing ~100 um').")
    sf = [(2.31, 0.1778, "steady (equal readings at t = 60-250; t units not stated in the sheet)"), (1.82, 0.1662, "steady (5 equal readings)"),
          (1.33, 0.1453, "steady ('Slope stabilized here: we checked it')"),
          (0.85, 0.1116, "near steady (0.1122 -> 0.1116 from t = 780 to 960)"),
          (0.20, 0.0552, "still falling slowly (0.0558 -> 0.0552 from t = 1320 to 1500)"),
          (0.53, 0.0761, "rising step after 0.20; 0.0761 at 600 and at the next row (t = 7200, as typed); sheet's 'S (final)' cell says 0.0726 (the first reading)")]
    for q_, s_, note in sf:
        P(f"   Qs,in = {q_:4.2f} mL/s  S = {s_:.4f}  {note}")
    Qsf = np.array([x[0] for x in sf]); Ssf = np.array([x[1] for x in sf])
    for lab, m in (("all 6", np.ones(6, bool)), ("4 steady/near-steady (Qs >= 0.85)", Qsf >= 0.85)):
        c, C = np.polyfit(np.log(Qsf[m]), np.log(Ssf[m]), 1, cov=True) if m.sum() > 3 else (np.polyfit(np.log(Qsf[m]), np.log(Ssf[m]), 1), None)
        e = np.sqrt(C[0, 0]) if C is not None else np.nan
        P(f"   ln S vs ln Qs,in ({lab}): alpha_fixed = {c[0]:.3f} +- {e:.3f}  -> Qs ~ S^{1/c[0]:.2f}")
    qf = 12.02e-6 / 0.01905
    P(f"   q = {qf*1e4:.2f} cm2/s, Re = q/nu = {qf/nu:.0f}; at S = 0.145: h_lam = {(3*nu*qf/(g*0.145))**(1/3)*1e3:.2f} mm, "
      f"h_turb = {(qf*D**(1/6)/(5.9*g**.5*0.145**.5))**(3/5)*1e3:.2f} mm (D = 144 um assumed for h_turb only)")
    P("   Expected alpha_fixed at fixed width and Qw: EH + Manning 1/1.65 = 0.61; MPM far above threshold 1/1.05 = 0.95; laminar tau*^2: 0.75;")
    P("   any law with a threshold gives a smaller alpha_fixed near threshold.")

    P("=" * 100)
    P("7. WIDTH AGAINST DISCHARGE AND SLOPE (steady phases with a width): ln b = c + r ln Qw + p ln S.")
    P("   GRLP threshold (turbulent, Manning-Strickler): r = 1, p = 7/6. Constant Shields stress in LAMINAR flow")
    P("   (tau* ~ q^(1/3) S^(2/3) = const): r = 1, p = 2.")
    Xw = np.column_stack([np.ones(len(sb)), np.log([r['Qw'] for r in sb]), np.log([r['S'] for r in sb])])
    cw = np.linalg.lstsq(Xw, yb, rcond=None)[0]
    s2w = ((yb - Xw @ cw)**2).sum() / (len(yb) - 3)
    sew = np.sqrt(np.diag(s2w * np.linalg.inv(Xw.T @ Xw)))
    P(f"   r = {cw[1]:.2f} +- {sew[1]:.2f}, p = {cw[2]:.2f} +- {sew[2]:.2f} (n = {len(yb)}, dof = {len(yb)-3})")
    for lab, hfun in (("laminar", lambda q, S: (3 * nu * q / (g * S))**(1/3)),
                      ("turbulent M-S", lambda q, S: (q * D**(1/6) / (5.9 * g**.5 * S**.5))**(3/5))):
        ts = np.array([hfun(r['Qw'] * mLs / r['b'], r['S']) * r['S'] / (R * D) for r in sb])
        P(f"   tau* from the {lab:13s} depth, steady phases: mean {ts.mean():.3f}, sd {ts.std(ddof=1):.3f}, "
          f"CV {ts.std(ddof=1)/ts.mean():.2f}, range {ts.min():.2f}-{ts.max():.2f} (n = {len(ts)})")

    P("=" * 100)
    P("8. RESPONSE TIME: measured e-folding T (section 2 fits) against the slowest mode of linear diffusion on a")
    P("   L = 4 m profile with a flux (Neumann) inlet and fixed (Dirichlet) outlet: T = 4 L^2/(pi^2 kappa),")
    P("   kappa = n Q_s/(S b (1 - lambda_p)) (GRLP's diffusivity, grlp.py l. 1065, written with n). b = 0.30 m")
    P("   (about the reference wetted width), S = 0.072 (mean reference slope). Q_s as SOLID volume flux.")
    for nlab, n in (("GRLP n = 7/6", 7/6), ("n = 1/alpha (pooled fit)", 1/alpha), ("fixed-width flume n = 2", 2.0)):
        for qlab, Qsb in (("Qs,in 1.29", 1.29), ("Qs,out ~3 (Ctrl late)", 2.9)):
            kap = n * solid(Qsb) / (0.072 * 0.30 * (1 - lambda_p))
            T = 4 * L_flume**2 / (np.pi**2 * kap)
            P(f"   {nlab:26s} {qlab:22s}: kappa = {kap:.2e} m2/s, T = {T/60:8.0f} min")
    P("   Measured T after steps: 38-58 min (Qw steps up and returns), 130-225 min (Qs steps, Qw/2) (section 2).")

    P("=" * 100)
    P("9. MASS NEEDED FOR GRLP'S NEW EQUILIBRIUM AFTER Qs,in x2 (outlet fixed, slope pivots about it):")
    S0 = [r for r in rows if r['run'] == 'IQs_DQs' and r['lab'] == 'spin-up ref'][0]['S']
    S1g = S0 * 2.016**(6/7)
    for bv in (0.30, 0.50):
        Vneed = 0.5 * (S1g - S0) * L_flume**2 * bv
        Pe = 2.6 - 1.29
        P(f"   S {S0:.4f} -> GRLP {S1g:.4f}: inlet rise {(S1g-S0)*L_flume*100:.1f} cm; wedge volume (bulk) "
          f"0.5 dS L^2 b = {Vneed*1e3:.0f} L for b = {bv} m; at the excess supply {Pe:.2f} mL/s this takes "
          f"{Vneed/(Pe*mLs)/3600:.0f} h (the phase lasted 4 h).")
    Vdel = (2.6 - 1.29) * mLs * 240 * 60
    P(f"   Excess delivered in 240 min: {Vdel*1e3:.1f} L (bulk). Measured: inlet +3.0 cm (30.0 -> 33.0, supplement),")
    P(f"   which as a full-length wedge (0.5 x 0.03 m x 4 m x b) is {0.5*0.03*4*0.30*1e3:.0f} L (b = 0.30 m) to "
      f"{0.5*0.03*4*0.50*1e3:.0f} L (b = 0.50 m).")

    P("=" * 100)
    P("10. TRANSPORT LAWS EVALUATED AT THE MEASURED WIDTH AND SLOPE (no width closure, no fitted coefficient):")
    P("    Q_pred = b q_s(tau*), tau* = h S/(R D) with h from the laminar or the turbulent (GRLP Manning-Strickler) estimate.")
    P("    WP-MPM: q_s = 3.97 sqrt(RgD^3) (tau* - 0.0495)^1.5 (Wong & Parker 2006, as in GRLP);")
    P("    EH: q_s = 0.05/C_f sqrt(RgD^3) tau*^2.5, C_f = g h S/u^2 (Engelund-Hansen, as in FluvTree sand.py);")
    P(f"    LMC: q_s = 10.6 sqrt(RgD^3) (tau* - tc)(sqrt(tau*) - sqrt(tc) + 0.025), Lajeunesse et al. (2010) Eq. 35 (VERIFIED on the")
    P(f"    page image), turbulent-flow law; tc = {tc_SW:.3f} (Soulsby-Whitehouse, from memory).")
    P("    ratio_in = Q_pred / Qs,in(solid); ratio_out = Q_pred / Qs,out(solid, mean of window). Steady phases with a width.")
    qref = (R * g * D**3)**.5
    laws = {
        "WP-MPM": lambda ts, h, u, S: 3.97 * qref * max(ts - tau_c_grlp, 0)**1.5,
        "EH": lambda ts, h, u, S: 0.05 / (g * h * S / u**2) * qref * ts**2.5,
        "LMC": lambda ts, h, u, S: 10.6 * qref * max(ts - tc_SW, 0) * (max(ts, tc_SW)**.5 - tc_SW**.5 + 0.025),
    }
    hfuns = {"lam": lambda q, S: (3 * nu * q / (g * S))**(1/3),
             "turb": lambda q, S: (q * D**(1/6) / (5.9 * g**.5 * S**.5))**(3/5)}
    hdr = f"    {'run':8s} {'phase':22s}" + "".join(f" {l+'/'+hn:>12s}" for l in laws for hn in hfuns)
    P("    ratio_in:"); P(hdr)
    store = {(l, hn): [] for l in laws for hn in hfuns}
    store_o = {(l, hn): [] for l in laws for hn in hfuns}
    for r in sb:
        line = f"    {r['run']:8s} {r['lab']:22s}"
        for l, f in laws.items():
            for hn, hf in hfuns.items():
                q = r['Qw'] * mLs / r['b']; h = hf(q, r['S']); u = q / h
                Qp = r['b'] * f(h * r['S'] / (R * D), h, u, r['S'])
                ri = Qp / solid(r['Qs']); store[(l, hn)].append(ri)
                if np.isfinite(r['qo']):
                    store_o[(l, hn)].append(Qp / solid(r['qo']))
                line += f" {ri:12.2f}"
        P(line)
    P("    summary over steady phases: geometric mean ratio (and sd of ln ratio)")
    for k in store:
        a_ = np.log(store[k]); o_ = np.log(store_o[k])
        P(f"      {k[0]:6s} {k[1]:4s}: vs Qs,in {np.exp(a_.mean()):6.2f} (sd ln {a_.std(ddof=1):.2f});  vs Qs,out {np.exp(o_.mean()):6.2f} (sd ln {o_.std(ddof=1):.2f})")


if __name__ == "__main__":
    main()
