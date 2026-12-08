"""Thread geometry and hydraulics in the Grenoble gravel braided flume, run UC1_C1_SF_02
(Johannot & Recking 2026, doi:10.57745/QM4ZOO), one dry-bed DEM at a time.

Run: /home/awickert/anaconda3/bin/python -I regime.py H1 [H2 ...] > regime.out

REUSED (named so the methods match the earlier sand-flume work):
- Thread picking: scipy find_peaks on the negated, smoothed section; relief = prominence (depth below the
  LOWER adjacent bar top); width at half relief (peak_widths rel_height 0.5) - as
  docs/analysis-tofelde-2019/scan_geometry.py and docs/analysis-thread-lifecycle/lifecycle.py.
- Chain filter along the stream (lifecycle.chain_filter): keeps threads that continue for >= LMIN sections,
  to drop isolated pits.
- Stage: ONE water level across the section carrying the discharge, every cell below it wet; threads divided
  at the highest point between neighboring thalwegs; per-cell Manning-Strickler q = 8.1 (h/k_s)^(1/6)
  sqrt(g h S) h - as docs/analysis-bank-balance/threads_test.py mode (a).
NEW here: k_s from D84 (gravel), Froude and Reynolds numbers per thread, Shields stress against two
critical values.

Every threshold is a PROPOSAL and is printed with its value.
"""
import sys
import numpy as np
import rasterio
from scipy.ndimage import median_filter
from scipy.signal import find_peaks, peak_widths
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-thread-lifecycle')
import lifecycle  # noqa: E402

RAW = 'data/raw/UC1_C1_SF_02_%s_DEM.tiff'
SDE = dict(H1=1.55e-3, H2=1.41e-3, H3=1.20e-3, H4=0.99e-3)       # Metadata_DEM.txt, SDE z [m]
QEND = dict(H1=1.374e-3, H2=1.573e-3, H3=1.415e-3, H4=1.213e-3)  # forcing.out: Q_meas, last 5-min step of each hour [m3/s]
MSOUT = dict(H1=1.16, H2=4.24, H3=3.47, H4=1.44)  # kg caught at the outlet in each hour (Metadata_Msout_TransportedGSD.txt)
QPEAK = 1.591e-3                                                  # forcing.out: peak step median
QGW = 0.027e-3                                                    # preprint: groundwater loss for SF runs
D50 = 1.34e-3      # PROPOSED proxy: D50 of the outlet catch of this run (forcing.out); bed D50 not published
D84 = 2.8e-3       # preprint l. 99-100
R, g, nu = 1.65, 9.81, 1.0e-6
TC = 0.0495

X0, X1 = 0.5, 7.0  # PROPOSED reach: below the inlet fan/feeder (x < 0.35 m) and above the outlet end (x > 7.2 m)
Y0, Y1 = 0.03, 1.46  # PROPOSED: 3 cm off each wall
DXS = 0.02         # section spacing [m]
SMOOTH = 5         # cells (10.5 mm) running median across, PROPOSED
LMIN = 5           # chain filter: >= 5 sections (10 cm), PROPOSED
KS_LIST = (2.0, 2.5, 3.0, 0.0)  # k_s / D84; 0 = Ferguson 2007 VPE (check at low h/D84)

PROM = 2 * max(SDE.values())  # >= twice the worst DEM vertical error (3.1 mm), PROPOSED


CELL = 0.0021       # m, common grid for all DEMs (about 3 x the 0.70 mm DEM pixel)


def load(tag):
    """The four DEMs have different extents (bounds differ by up to 0.7 m in x), so each is averaged onto ONE
    common grid: x X0..X1, y Y0..Y1, CELL spacing (rasterio window by bounds, average resampling).
    Returns Z[y, x] with y increasing, x, y, dx."""
    from rasterio.windows import from_bounds
    from rasterio.enums import Resampling
    nx = int(round((X1 - X0) / CELL)); ny = int(round((Y1 - Y0) / CELL))
    with rasterio.open(RAW % tag) as s:
        w = from_bounds(X0, Y0, X1, Y1, s.transform)
        a = s.read(1, window=w, out_shape=(ny, nx), resampling=Resampling.average, masked=True, boundless=True)
    a = a.astype(np.float64).filled(np.nan)
    x = X0 + CELL * (np.arange(nx) + 0.5)
    y = Y1 - CELL * (np.arange(ny) + 0.5)
    return a[::-1], x, y[::-1], CELL


def threads_of(Z, y, dx):
    """T[j] = list of threads at section j (every DXS), as lifecycle.section_threads plus division points."""
    step = int(round(DXS / dx))
    js = np.arange(0, Z.shape[1], step)
    T = []
    for j in js:
        c = Z[:, j]
        ok = np.isfinite(c)
        if ok.sum() < 0.9 * len(c):
            T.append([]); continue
        cs = median_filter(np.where(ok, c, np.nanmedian(c)), size=SMOOTH, mode='nearest')
        pk, pr = find_peaks(-cs, prominence=PROM)
        out = []
        if len(pk):
            pdat = (pr['prominences'], pr['left_bases'], pr['right_bases'])
            w = peak_widths(-cs, pk, rel_height=0.5, prominence_data=pdat)[0]
            wb = peak_widths(-cs, pk, rel_height=1.0, prominence_data=pdat)[0]
            for i, p in enumerate(pk):
                out.append(dict(k=p, y=y[p], z=cs[p], relief=pr['prominences'][i], w=w[i] * dx, wbank=wb[i] * dx))
        T.append(out)
    return js, T


def qcell(h, S, ks):
    """ks > 0: Manning-Strickler with that k_s; ks == 0: Ferguson (2007) variable-power equation, a1 6.5, a2 2.5, D84."""
    hh = np.maximum(h, 1e-12)
    if ks > 0:
        return 8.1 * (hh / ks) ** (1 / 6) * np.sqrt(g * h * S) * h
    r = hh / D84
    return 6.5 * 2.5 * r / np.sqrt(6.5 ** 2 + 2.5 ** 2 * r ** (5 / 3)) * np.sqrt(g * h * S) * h


def stage(cs, S, Q, ks, dx):
    lo, hi = cs.min(), cs.min() + 0.1
    for _ in range(60):
        eta = 0.5 * (lo + hi)
        h = np.clip(eta - cs, 0, None)
        lo, hi = (eta, hi) if qcell(h, S, ks).sum() * dx < Q else (lo, eta)
    h = np.clip(hi - cs, 0, None)
    return hi, h, qcell(h, S, ks)


def tc_lamb(S):
    return 0.15 * S ** 0.25   # Lamb, Dietrich & Venditti 2008 (JGR), slope-dependent critical Shields


def pct(v, qs=(25, 50, 75)):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return ' '.join('%.3g' % np.percentile(v, q) for q in qs) + ' (n %d)' % len(v) if len(v) else 'n 0'


def main():
    print(__doc__)
    Dstar = D50 * (R * g / nu ** 2) ** (1 / 3)
    TC_SW = 0.30 / (1 + 1.2 * Dstar) + 0.055 * (1 - np.exp(-0.020 * Dstar))
    print('PARAMETERS: D50 %.2f mm (PROPOSED proxy, outlet catch), D84 %.1f mm (preprint), R %.2f, nu %.1e m2/s (20 C assumed)'
          % (D50 * 1e3, D84 * 1e3, R, nu))
    print('  DEMs averaged onto one common grid of %.1f mm cells (PROPOSED); reach x %.1f-%.1f m, y %.2f-%.2f m (PROPOSED); sections every %.0f cm'
          % (CELL * 1e3, X0, X1, Y0, Y1, DXS * 100))
    print('  thread: local minimum of the %d-cell (%.1f mm) running median across, prominence >= %.1f mm = 2 x worst SDE z of '
          'the four DEMs (PROPOSED); kept if it chains along the stream for >= %d sections (%.0f cm; lifecycle.chain_filter, '
          'link within 1 width) (PROPOSED)' % (SMOOTH, SMOOTH * CELL * 1e3, PROM * 1e3, LMIN, LMIN * DXS * 100))
    print('  critical Shields: 0.0495 (Wong & Parker 2006); slope-corrected 0.15 S^0.25 (Lamb et al. 2008, CHOSEN); for reference '
          'Soulsby-Whitehouse at D* %.1f: %.4f' % (Dstar, TC_SW))
    print('  Q in the channel = measured Q_in at the end of the hour before the scan minus 0.027 L/s (preprint).')

    for tag in sys.argv[1:]:
        Z, x, y, dx = load(tag)
        print('\n' + '=' * 100)
        print('DEM %s: %d x %d cells of %.2f mm in the reach; NaN fraction %.3f; SDE z %.2f mm' % (
            tag, Z.shape[1], Z.shape[0], dx * 1e3, np.isnan(Z).mean(), SDE[tag] * 1e3))
        # noise proxy
        sm = median_filter(np.nan_to_num(Z, nan=0.0), size=(3, 1))
        r = (Z - sm)[3:-3]
        print('  noise proxy: std of z minus 3-cell median across = %.2f mm' % (np.nanstd(r) * 1e3))
        # reach slope
        med = np.nanmedian(Z, axis=0); mn = np.array([np.nanmin(median_filter(np.nan_to_num(Z[:, j], nan=np.nanmedian(Z[:, j])), SMOOTH))
                                                    for j in range(Z.shape[1])])
        S_med = -np.polyfit(x, med, 1)[0]; S_min = -np.polyfit(x, mn, 1)[0]
        print('  REACH SLOPE (least squares on x over x %.1f-%.1f m): section median %.4f; section minimum (thalweg) %.4f' % (X0, X1, S_med, S_min))
        print('  along-thread slope = S / sinuosity would be lower; sinuosity NOT measured')
        js, T = threads_of(Z, y, dx)
        T = lifecycle.chain_filter([T], 1.0, LMIN)[0]
        n = np.array([len(t) for t in T])
        allt = [t for tt in T for t in tt]
        print('  GEOMETRY: sections %d; threads per section: mean %.2f, distribution %s' % (
            len(T), n.mean(), ' '.join('%d:%d' % (k, np.sum(n == k)) for k in range(0, 8))))
        for xa, xb in ((0.5, 3.75), (3.75, 7.0)):
            sel = (x[js] >= xa) & (x[js] < xb)
            print('    x %.2f-%.2f m: threads per section mean %.2f' % (xa, xb, n[sel].mean()))
        print('    relief below lower bar top [mm] quartiles: %s' % pct([t['relief'] * 1e3 for t in allt]))
        print('    width at half relief [cm]: %s;  width at the lower bar top [cm]: %s' % (
            pct([t['w'] * 100 for t in allt]), pct([t['wbank'] * 100 for t in allt])))
        print('    width/relief (half-relief width / relief): %s' % pct([t['w'] / t['relief'] for t in allt]))
        # hydraulics
        Qin = QEND[tag]; Q = Qin - QGW
        msout = MSOUT[tag] / 3600.0 * 1e3
        cases = [('DEM own slope', S_med, k) for k in KS_LIST] + \
                [('structure slope (preprint)', 0.0116, k) for k in (2.5, 0.0)] + \
                [('structure + DEM slope (HYPOTHESIS: DEM frame tilted with the flume)', 0.0116 + S_med, k) for k in (2.5, 0.0)]
        print('  HYDRAULICS at Q_in %.3f L/s (end of the hour; channel %.3f L/s). Slope is UNCERTAIN (see dodcheck.out): three cases.' % (
            Qin * 1e3, Q * 1e3))
        print('  Bed load (Wong-Parker 2006: q* = 3.97 (theta - 0.0495)^1.5, theta = h S/(R D50) per cell, solids density 2650 kg/m3)'
              ' summed across each section, median over sections, against the outlet catch of the hour, %.2f g/s.' % msout)
        for slab, S, ksr in cases:
            ks = ksr * D84
            rows, qsec = [], []
            for jj, j in enumerate(js):
                c = Z[:, j]
                if np.isnan(c).mean() > 0.1 or not T[jj]:
                    continue
                cs = median_filter(np.where(np.isfinite(c), c, np.nanmedian(c)), size=SMOOTH, mode='nearest')
                eta, h, q = stage(cs, S, Q, ks, dx)
                th_c = h * S / (R * D50)
                qsec.append((3.97 * np.sqrt(R * g * D50 ** 3) * np.maximum(th_c - TC, 0) ** 1.5).sum() * dx * 2650 * 1e3)
                th = sorted(T[jj], key=lambda t: t['k'])
                ks_ = [t['k'] for t in th]
                div = [0] + [ks_[i] + int(np.argmax(cs[ks_[i]:ks_[i + 1] + 1])) for i in range(len(ks_) - 1)] + [len(cs) - 1]
                for i, t in enumerate(th):
                    a, b = div[i], div[i + 1]
                    hh, qq = h[a:b + 1], q[a:b + 1]
                    wet = hh > 0
                    if not wet.any():
                        continue
                    Qw = qq.sum() * dx; A = hh.sum() * dx; W = wet.sum() * dx
                    hbar = A / W; U = Qw / A
                    rows.append(dict(x=x[j], share=Qw / Q, hmax=hh.max(), hbar=hbar, W=W, U=U, Fr=U / np.sqrt(g * hbar),
                                     Re=U * hbar / nu, ts=hbar * S / (R * D50), tsmax=hh.max() * S / (R * D50),
                                     sub=hbar / D84, spill=float(eta > t['z'] + t['relief'])))
            main = [r for r in rows if r['share'] >= 0.25]   # PROPOSED: a 'main thread' carries >= 1/4 of Q
            law = ('Manning-Strickler k_s %.1f D84 = %.1f mm' % (ksr, ks * 1e3)) if ksr > 0 else 'Ferguson 2007 VPE (a1 6.5, a2 2.5, D84)'
            print('  --- S %.4f (%s), %s: wet threads %d, main (share >= 0.25, PROPOSED) %d' % (S, slab, law, len(rows), len(main)))
            print('    predicted section bed load [g/s]: %s  (measured outlet %.2f g/s)' % (pct(qsec), msout))
            if not main:
                continue
            for nm, key, sc in (('share of Q', 'share', 1), ('mean depth hbar [mm]', 'hbar', 1e3), ('max depth [mm]', 'hmax', 1e3),
                                ('wet width [cm]', 'W', 100), ('U [m/s]', 'U', 1), ('Froude', 'Fr', 1), ('Reynolds U hbar/nu', 'Re', 1),
                                ('hbar / D84', 'sub', 1), ('Shields (hbar, D50)', 'ts', 1), ('Shields (hmax, D50)', 'tsmax', 1),
                                ('stage above lower bar top (1 = spills)', 'spill', 1)):
                print('    main threads %-40s %s' % (nm, pct([r[key] * sc for r in main])))
            ts = np.array([r['ts'] for r in main]); tm = np.array([r['tsmax'] for r in main])
            print('    Shields/0.0495 (hbar): %s ; Shields/tc_Lamb(S)=%.4f (hbar): %s ; thalweg (hmax) / tc_Lamb: %s' % (
                pct(ts / TC), tc_lamb(S), pct(ts / tc_lamb(S)), pct(tm / tc_lamb(S))))
            print('    fraction of main threads with Fr > 1: %.2f; Fr > 0.8: %.2f' % (
                np.mean([r['Fr'] > 1 for r in main]), np.mean([r['Fr'] > 0.8 for r in main])))
            if ksr == 2.5:
                np.savetxt('regime_main_%s_S%.4f.csv' % (tag, S), np.array([[r[k] for k in ('x', 'share', 'hbar', 'hmax', 'W', 'U', 'Fr', 'Re', 'ts', 'tsmax')]
                                                                for r in main]), delimiter=',', fmt='%.5g',
                           header='x_m,share,hbar_m,hmax_m,W_m,U_ms,Fr,Re,shields_hbar_D50,shields_hmax_D50 (S %.4f, MS k_s 2.5 D84)' % S)

if __name__ == '__main__':
    main()
