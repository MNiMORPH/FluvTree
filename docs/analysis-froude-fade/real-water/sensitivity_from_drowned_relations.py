"""Sensitivity w = dE_up/dh_L implied by drowned-flow (submergence) relations.

All algebra here is the analyst's (not the sources'). Sources of each relation
are in REPORT.md next to this file.

Setup. A control passes a fixed unit discharge q. Free (modular) flow:
q = C H1^(3/2). Drowned flow: q = f(s) C H1^(3/2), with s = H2/H1 the
submergence ratio (downstream head over upstream energy head, both above the
crest). Holding q fixed and differentiating,

    w = dH1/dH2 = -f'(s) / (1.5 f(s) - s f'(s)).

Check: the ideal lossless relation, q = h_L sqrt(2 g (E - h_L)), gives
f = s sqrt(2 (1 - s)) / (2/3)^1.5 (s >= 2/3) and the formula returns w = 3 - 2/s, which is
1 - Fr_L^2 written in s = h_L/E (Fr_L^2 = 2/s - 2). The script verifies this
numerically below.

Mapping to x = 1 - Fr^2: x(s) = 3 - 2/s (ideal lossless map, an assumption).
Rounding model (from the task): w = 0 for x < -d, (x + d)^2/(4 d) for |x| < d,
w = x for x > d. A shifted version replaces x by x - x0.

Run: /home/awickert/anaconda3/bin/python sensitivity_from_drowned_relations.py
"""
import numpy as np
from scipy.optimize import least_squares

np.set_printoptions(precision=4, suppress=True)

# ---------------------------------------------------------------- relations
def f_ideal(s):
    # drowned lossless q = h sqrt(2 g (E - h)), normalized by the free
    # q = (2/3)^1.5 sqrt(g) E^1.5; equals 1 at s = 2/3; f = 1 below (modular)
    s = np.asarray(s, float)
    fd = s * np.sqrt(2 * np.clip(1 - s, 0, None)) / (2 / 3) ** 1.5
    return np.where(s < 2 / 3, 1.0, fd)


def make_villemonte(n=1.5, m=0.385):
    # Villemonte (1947) via Cassiopee docs: K = [1 - (h2/h1)^n]^0.385
    return lambda s: np.clip(1 - s ** n, 0, None) ** m


def make_zachoval(h_over_P):
    # Zachoval et al. (2019) Eqs. 23-24
    r = 0.71 + 0.18 * np.arctan(h_over_P ** 0.71)
    def f(s):
        chi = np.clip((s - r) / (1 - r), 0, 1)
        return (1 - chi ** 1.5) ** 0.4
    f.r = r
    return f


def make_dflowfm(Cd0, p):
    # D-Flow FM enloss.f90 (Villemonte/Sieben): q = q_free sqrt(1 - s^p)
    return lambda s: np.sqrt(np.clip(1 - s ** p, 0, None))


def dflowfm_params(m_up, m_dn, E_over_L, dstar, CD1=1.0, CD2=10.0):
    a = np.exp(-0.5 * E_over_L)
    Cd0 = CD1 * (a * (1 - 0.25 * np.exp(-0.5 * m_up))
                 + (1 - a) * (0.8 + 0.65 * np.exp(-0.1 * m_dn)))
    v1 = (1 + dstar * (1 - np.exp(-m_dn / CD2))) ** -2
    v2 = (1 + dstar) ** -2
    p = 27.0 / (4 * Cd0 ** 2) / max(0.001, v1 - v2)
    return Cd0, p


def make_table(s_pts, f_pts):
    s_pts = np.asarray(s_pts, float); f_pts = np.asarray(f_pts, float)
    def f(s):
        return np.interp(s, s_pts, f_pts, left=1.0, right=0.0)
    f.pts = (s_pts, f_pts)
    return f


# HEC-RAS 5.0 Ref. Manual Fig. 5-8, digitized (percent submergence, factor)
hecras = make_table([0.76, 0.84, 0.88, 0.90, 0.92, 0.94, 0.96, 0.98, 0.995, 1.0],
                    [1.00, 0.99, 0.965, 0.93, 0.88, 0.82, 0.72, 0.575, 0.40, 0.0])
# Bos (1989) Fig. 4.11, triangular-profile broad-crested weir, digitized
bos411 = make_table([0.80, 0.845, 0.87, 0.91, 0.935, 0.955, 0.965, 0.985, 0.995, 1.0],
                    [1.00, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50, 0.30, 0.10, 0.0])


def w_of(f, s, ds=1e-5, smooth_table=False):
    if smooth_table:
        # piecewise-linear table: use a centered difference over a wider step
        ds = 2e-3
    fp = (f(s + ds) - f(s - ds)) / (2 * ds)
    fv = f(s)
    den = 1.5 * fv - s * fp
    with np.errstate(divide='ignore', invalid='ignore'):
        w = np.where(den > 0, -fp / den, 1.0)
    return np.clip(w, 0, 1)


def x_of(s):
    return 3 - 2 / s


def w_round(x, d, x0=0.0):
    y = x - x0
    return np.where(y < -d, 0.0, np.where(y > d, y, (y + d) ** 2 / (4 * d)))


def s_at_f(f, target):
    s = np.linspace(0.0005, 0.9999, 200000)
    fv = f(s)
    idx = np.where(fv <= target)[0]
    return s[idx[0]] if len(idx) else np.nan


def s_at_w(f, target, table=False):
    s = np.linspace(0.01, 0.999, 20000)
    w = w_of(f, s, smooth_table=table)
    idx = np.where(w >= target)[0]
    return s[idx[0]] if len(idx) else np.nan


def fit(f, table=False, shifted=False):
    s = np.linspace(0.40, 0.98, 600)
    w = w_of(f, s, smooth_table=table)
    x = x_of(s)
    if shifted:
        res = least_squares(lambda p: w_round(x, abs(p[0]) + 1e-6, p[1]) - w,
                            [0.2, 0.0])
        d, x0 = abs(res.x[0]), res.x[1]
    else:
        res = least_squares(lambda p: w_round(x, abs(p[0]) + 1e-6) - w, [0.2])
        d, x0 = abs(res.x[0]), 0.0
    rms = np.sqrt(np.mean(res.fun ** 2))
    return d, x0, rms


# ---------------------------------------------------------------- checks
print("=" * 78)
print("CHECK 1: formula w = -f'/(1.5 f - s f') on the ideal lossless relation")
s = np.array([0.67, 0.7, 0.8, 0.9, 0.95])
print(" s           :", s)
print(" w numeric   :", w_of(f_ideal, s))
print(" 3 - 2/s     :", 3 - 2 / s)
print(" max abs diff:", np.max(np.abs(w_of(f_ideal, s) - (3 - 2 / s))))

print()
print("CHECK 2: Bos (1989) Eq. 1-117 modular limit, ideal C_d = 1, u = 3/2:")
print(" ML = 1 - xi (v_c^2/2g)/H1 with v_c^2/2g = H1/3 and v_2 ~ 0")
for xi in [1.0, 0.8, 0.5, 0.3, 0.27]:
    print(f"  xi = {xi:4.2f}  ->  ML = {1 - xi / 3:.3f}")

# ---------------------------------------------------------------- relations
rels = []
rels.append(("Ideal lossless (task rule)", f_ideal, False))
rels.append(("Villemonte n=1.5 (sharp-crested, h2/h1)", make_villemonte(1.5), False))
for hp in [0.1, 0.5, 1.0, 3.0]:
    fz = make_zachoval(hp)
    rels.append((f"Zachoval 2019 h/P={hp} (ML={fz.r:.3f})", fz, False))
for lab, mu, md, EL, ds_ in [("vertical faces, long crest", 0, 0, 0.2, 5),
                             ("1:4 faces, long crest", 4, 4, 0.2, 5),
                             ("vertical faces, low weir d*=0.5", 0, 0, 0.2, 0.5)]:
    Cd0, p = dflowfm_params(mu, md, EL, ds_)
    rels.append((f"D-Flow FM Villemonte, {lab} (Cd0={Cd0:.3f}, p={p:.1f})",
                 make_dflowfm(Cd0, p), False))
rels.append(("HEC-RAS Fig 5-8 (digitized)", hecras, True))
rels.append(("Bos Fig 4.11 triangular (digitized)", bos411, True))

print()
print("=" * 78)
print("Per relation. s = H2/H1 (or h2/h1 where the relation uses levels).")
print("ML_1% = s at which Q/Q_free = 0.99 (the Bos/ISO definition).")
print("s(w=..) = s at which the implied sensitivity w = dH1/dH2 first reaches")
print("the value; x = 3 - 2/s is the ideal-map Froude coordinate 1 - Fr^2.")
print("Ideal: ML = 2/3, w(s) = 3 - 2/s, w=0.1 at s=0.690, w=0.5 at s=0.800.")
print("Fit A: delta only (x0 = 0), task model.  Fit B: delta and shift x0.")
print("Fits over s = 0.40-0.98. rms in units of w.")
print("-" * 78)
rows = []
for name, f, tab in rels:
    ml = s_at_f(f, 0.99)
    s01 = s_at_w(f, 0.01, tab); s10 = s_at_w(f, 0.10, tab); s50 = s_at_w(f, 0.5, tab)
    dA, _, rA = fit(f, tab, False)
    dB, x0B, rB = fit(f, tab, True)
    print(name)
    print(f"   ML_1% s={ml:.3f} (x={x_of(ml):+.3f})   "
          f"w=0.01 at s={s01:.3f} (x={x_of(s01):+.3f})   "
          f"w=0.1 at s={s10:.3f} (x={x_of(s10):+.3f})   "
          f"w=0.5 at s={s50:.3f} (x={x_of(s50):+.3f})")
    print(f"   Fit A: delta={dA:.3f} rms={rA:.3f}    "
          f"Fit B: delta={dB:.3f} x0={x0B:+.3f} rms={rB:.3f}")
    rows.append((name, ml, s01, s10, s50, dA, rA, dB, x0B, rB))

print()
print("w(s) table")
sg = np.array([0.3, 0.5, 0.6, 0.667, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.98])
print(" s      " + " ".join(f"{v:6.3f}" for v in sg))
print(" x      " + " ".join(f"{v:+6.2f}" for v in x_of(sg)))
for name, f, tab in rels:
    print(f" {name[:44]:44s}")
    print("        " + " ".join(f"{v:6.3f}" for v in w_of(f, sg, smooth_table=tab)))

# ---------------------------------------------------------------- lengths
print()
print("=" * 78)
print("Linearized steady Serre / Green-Naghdi equation about depth h0, Froude F:")
print("  (1 - F^2) eta + (F^2 h0^2 / 3) eta'' = 0")
print("  F < 1: standing waves, wavelength lambda = 2 pi h0 F / sqrt(3 (1 - F^2))")
print("  F > 1: monotone, e-folding length l = h0 F / sqrt(3 (F^2 - 1))")
print("Check against undular jump: F1 upstream, downstream F2 and h2 from Belanger.")
print(" F1    D2/D1   F2     h2/hc  lambda/h2  lambda/hc")
for F1 in [1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.4, 1.5]:
    r = 0.5 * (np.sqrt(1 + 8 * F1 ** 2) - 1)
    F2 = F1 / r ** 1.5
    h2hc = r / F1 ** (2 / 3)
    lam_h2 = 2 * np.pi * F2 / np.sqrt(3 * (1 - F2 ** 2))
    print(f" {F1:4.2f}  {r:6.3f}  {F2:5.3f}  {h2hc:5.3f}  {lam_h2:8.2f}  {lam_h2 * h2hc:8.2f}")
print("(Montes and Chanson 1998 Fig. 13: data 5.5-8.5 h_c for F0 = 1.05-1.5;")
print(" their theory about 11 at 1.05, 8 at 1.15, 6.5 at 1.25, 6 at 1.3-1.5.)")

print()
print("Non-hydrostatic adjustment length l/h0 = F/sqrt(3|1 - F^2|) against x = 1 - F^2")
for x in [0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01]:
    F = np.sqrt(1 - x)
    print(f"  x={x:5.2f}  F={F:5.3f}  l/h={F / np.sqrt(3 * x):6.2f}  lambda/h={2 * np.pi * F / np.sqrt(3 * x):6.2f}")

print()
print("Band where the non-hydrostatic length exceeds the hydrostatic one.")
print("Hydrostatic GVF: dh/dx = (S - Sf)/(1 - F^2), length L_h ~ h x / |S - Sf|.")
print("Set l = L_h with l = h/sqrt(3 x) (F ~ 1): x* = (|S - Sf| / sqrt 3)^(2/3).")
for dS in [1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
    print(f"  |S - Sf| = {dS:7.4f}  ->  delta ~ x* = {(dS / np.sqrt(3)) ** (2 / 3):.4f}")
print("Forcing over a length L (crest, sill, relief): l = L when x = h^2/(3 L^2):")
for Lh in [2, 5, 10, 20, 50]:
    print(f"  L/h = {Lh:3d}  ->  delta ~ {1 / (3 * Lh ** 2):.4f}")

print()
print("=" * 78)
print("Peterka (1958) Fig. 7 L/D2 (digitized) converted to L/h_c")
for F1, LD2 in [(2, 4.2), (3, 5.2), (4, 5.8), (5, 6.0), (6, 6.1), (9, 6.1)]:
    r = 0.5 * (np.sqrt(1 + 8 * F1 ** 2) - 1)
    print(f"  F1={F1}  D2/D1={r:.3f}  L/D2={LD2}  L/h_c={LD2 * r / F1 ** (2 / 3):.2f}")
print("Hager et al. (1990) roller (secondary form) L_r/h1 = -12 + 160 tanh(F1/20):")
for F1 in [2, 3, 4, 6, 9]:
    Lr = -12 + 160 * np.tanh(F1 / 20)
    print(f"  F1={F1}  L_r/h1={Lr:6.2f}  L_r/h_c={Lr / F1 ** (2 / 3):6.2f}")
