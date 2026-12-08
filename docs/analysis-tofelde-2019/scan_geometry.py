"""Channel geometry and stage from one laser-scan DEM of the SAFL terrace flume.

Run:  /home/awickert/anaconda3/bin/python -I scan_geometry.py > scan_geometry.out

Input: one processed DEM (GeoTIFF, 1 mm, box frame in m; inlet at x = 0.30,
outlet at x = 3.70). Scans were taken with the flow STOPPED (Tofelde et al.
2019, p. 612), so the DEM is a drained bed: it has no water surface.

Every definition and every chosen threshold is printed above the result that
uses it. Thresholds are PROPOSALS (marked "PROPOSED").
"""
import sys
import numpy as np
import rasterio
from scipy.signal import find_peaks, peak_widths
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.stats import spearmanr

DEM = sys.argv[1] if len(sys.argv) > 1 else \
    '/home/awickert/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif'

# ---------------- parameters ----------------
D = 144e-6          # m, mean grain size (paper p. 611)
Rsub = 1.65         # submerged specific gravity, quartz
g = 9.81
nu = 1.0e-6         # m2/s, water at ~20 C (temperature not reported)
Q_LIST = [95e-6, 63e-6]   # m3/s; 95 = protocol/Table 1 main channel; 63 = alt. spin-up of T runs
X0, X1 = 0.45, 1.50  # m, PROPOSED reach: below the inlet pond, above the tributary junction (x ~ 1.55-1.9)
Y_SEARCH = (0.80, 1.70)  # m, cross-flume window that holds the valley in this reach
DX_SEC = 0.02        # m, section spacing for the section table
SMOOTH_Y = 5         # px (mm), running median across each section before thread picking
PROM_MIN = 0.002     # m, PROPOSED min. prominence of a thread (2 x the 1 mm vertical resolution)
WALL_SLOPE = 0.5     # PROPOSED: mean cross-slope over WALL_RUN that marks a valley wall foot (~27 deg)
WALL_RUN = 20        # px (mm): the rise must be sustained over 2 cm (i.e. >= 10 mm), PROPOSED
TOP_SLOPE = 0.1      # (unused since the fixed-distance wall top below)
WALL_OUT = 50        # px (mm): wall 'top' taken 5 cm outward of the foot, PROPOSED (inner terraces make a slope rule unstable)
SLOPE_WIN = 0.05     # m, PROPOSED window for local thalweg slope (linear fit)
JUMP = 0.02          # m, PROPOSED: thalweg moves > this across between 1 cm sections = jump to another thread

print('=' * 78)
print('INPUT DEM:', DEM)
with rasterio.open(DEM) as src:
    z = src.read(1).astype(float)
    tr = src.transform
ny, nx = z.shape
dxp = tr.a
x = tr.c + dxp * (np.arange(nx) + 0.5)
y = tr.f + tr.e * (np.arange(ny) + 0.5)
print(f'grid {nx} x {ny}, pixel {dxp*1000:.1f} mm, x {x[0]:.4f}-{x[-1]:.4f} m, y {y[-1]:.4f}-{y[0]:.4f} m, '
      f'z {np.nanmin(z):.4f}-{np.nanmax(z):.4f} m, NaN cells {np.isnan(z).sum()}')
print('Parameters: D = %.0f um, R = %.2f, nu = %.1e m2/s, g = %.2f' % (D*1e6, Rsub, nu, g))
print(f'Reach x = {X0}-{X1} m (PROPOSED); y window {Y_SEARCH} m; section spacing {DX_SEC*100:.0f} cm')
print(f'Thread = local minimum of the section (running median {SMOOTH_Y} mm) inside the valley floor with '
      f'prominence >= {PROM_MIN*1000:.0f} mm (PROPOSED)')
print(f'Wall foot = first cell outward from the thalweg from which z rises >= {WALL_SLOPE*WALL_RUN:.0f} mm over the next {WALL_RUN} mm (mean slope {WALL_SLOPE}) (PROPOSED); '
      f'wall top = z at {WALL_OUT} mm outward of each foot (PROPOSED); a lower bound on the full wall where the wall is taller')

iy = np.where((y >= Y_SEARCH[0]) & (y <= Y_SEARCH[1]))[0]
iy = np.sort(iy)[::-1]        # rows run north to south; reorder so y increases
yy = y[iy]

def section(j):
    """Geometry of the section at column j. Returns dict."""
    zr = z[iy, j]
    zs = median_filter(zr, size=SMOOTH_Y, mode='nearest')
    k0 = int(np.argmin(zs))
    dz = np.gradient(uniform_filter1d(zs, 5), dxp)
    # walls
    def walk(step):
        k = k0
        n = WALL_RUN
        while n < k < len(zs) - 1 - n and (zs[k + step*n] - zs[k]) < WALL_SLOPE * n * dxp:
            k += step
        foot = k
        k2 = foot
        while 0 < k2 < len(zs) - 11:
            if step > 0 and np.all(np.abs(dz[k2:k2+10]) < TOP_SLOPE):
                break
            if step < 0 and k2 >= 10 and np.all(np.abs(dz[k2-9:k2+1]) < TOP_SLOPE):
                break
            k2 += step
            if k2 <= 0:
                break
        return foot, k2
    lf, _ = walk(-1)
    rf, _ = walk(+1)
    lt = max(lf - WALL_OUT, 0); rt = min(rf + WALL_OUT, len(zs) - 1)
    fl = zs[lf:rf+1]
    out = dict(j=j, x=x[j], y_thal=yy[k0], z_thal=zs[k0], z_raw_min=zr.min(),
               y_lfoot=yy[lf], y_rfoot=yy[rf], valley_w=yy[rf]-yy[lf],
               z_ltop=zs[lt], z_rtop=zs[rt], wall_h=0.5*(zs[lt]+zs[rt]) - 0.5*(zs[lf]+zs[rf]),
               floor_med=np.median(fl), floor_p90=np.percentile(fl, 90), lf=lf, rf=rf, zs=zs, k0=k0)
    # threads inside the floor
    pk, pr = find_peaks(-fl, prominence=PROM_MIN)
    threads = []
    if len(pk):
        w50 = peak_widths(-fl, pk, rel_height=0.5, prominence_data=(pr['prominences'], pr['left_bases'], pr['right_bases']))[0]
        w100 = peak_widths(-fl, pk, rel_height=1.0, prominence_data=(pr['prominences'], pr['left_bases'], pr['right_bases']))[0]
        for i, p in enumerate(pk):
            threads.append(dict(k=lf+p, y=yy[lf+p], z=fl[p], relief=pr['prominences'][i],
                                w_half=w50[i]*dxp, w_bank=w100[i]*dxp,
                                lbase=lf+pr['left_bases'][i], rbase=lf+pr['right_bases'][i]))
    out['threads'] = threads
    main = None
    if threads:
        main = min(threads, key=lambda t: t['z'])
    out['main'] = main
    return out

# ---------------- stitch check ----------------
print('\n' + '=' * 78)
print('SCAN-STITCH CHECK: median z of the y window, column to column, jumps > 1 mm in the reach')
jr = np.where((x >= X0 - 0.1) & (x <= X1 + 0.1))[0]
med = np.median(z[np.ix_(iy, jr)], axis=0)
dj = np.diff(med)
big = np.where(np.abs(dj) > 0.001)[0]
print('  n jumps > 1 mm:', len(big), ' at x [m]:', ', '.join(f'{x[jr[b]]:.3f} ({dj[b]*1000:+.1f} mm)' for b in big[:20]))

# ---------------- long profile (1 mm columns) ----------------
print('\n' + '=' * 78)
print('LONG PROFILE. thalweg = min of the 5 mm running-median section in each 1 mm column (paper: lowest point per '
      'cross section); valley floor = median z between the wall feet. Slopes: least squares on x.')
cols = np.where((x >= X0) & (x <= X1))[0]
S = [section(j) for j in cols]
xc = np.array([s['x'] for s in S]); zt = np.array([s['z_thal'] for s in S])
zf = np.array([s['floor_med'] for s in S]); yt = np.array([s['y_thal'] for s in S])
St = -np.polyfit(xc, zt, 1)[0]; Sf = -np.polyfit(xc, zf, 1)[0]
print(f'  mean thalweg slope (vs x)      S_t = {St:.4f}')
print(f'  mean valley-floor slope (vs x) S_f = {Sf:.4f}')
# sinuosity at 1 cm
step = int(round(0.01 / dxp))
xs1, ys1, zs1 = xc[::step], yt[::step], zt[::step]
dyy = np.diff(ys1); jumps = np.abs(dyy) > JUMP
seg = np.hypot(np.diff(xs1), np.where(jumps, 0.0, dyy))
L_path = seg.sum(); L_str = xs1[-1] - xs1[0]
print(f'SINUOSITY: thalweg sampled every 1 cm; steps with |dy| > {JUMP*100:.0f} cm counted as jumps to another '
      f'thread and given zero lateral length (PROPOSED)')
print(f'  n steps {len(dyy)}, n jumps {jumps.sum()}, path {L_path:.3f} m, straight {L_str:.3f} m, '
      f'sinuosity {L_path/L_str:.3f}; slope along the thread = S_t / sinuosity = {St/(L_path/L_str):.4f}')
# local slope along x of the thalweg, window SLOPE_WIN
hw = int(round(SLOPE_WIN / 2 / dxp))
Sloc = np.full(len(xc), np.nan)
for i in range(hw, len(xc) - hw):
    Sloc[i] = -np.polyfit(xc[i-hw:i+hw+1], zt[i-hw:i+hw+1], 1)[0]
v = Sloc[np.isfinite(Sloc)]
print(f'LOCAL THALWEG SLOPE: linear fit over {SLOPE_WIN*100:.0f} cm of x, every 1 mm (along x; divide by '
      f'sinuosity for along-thread)')
print('  percentiles 5/25/50/75/95: ' + ' '.join(f'{q:.4f}' for q in np.percentile(v, [5, 25, 50, 75, 95])),
      f' fraction < 0.01: {np.mean(v < 0.01):.2f}, fraction <= 0: {np.mean(v <= 0):.2f}')

# ---------------- sections ----------------
print('\n' + '=' * 78)
print('SECTIONS every %.0f cm. Columns:' % (DX_SEC * 100))
print('  x: section position [m]; y_th: thalweg y [m]; Vw: valley width between wall feet [cm]; Hw: wall height, rise over 5 cm outward of each foot, mean of both sides '
      'mean of (top - foot) on both sides [mm];')
print('  Hv: relief of thalweg below the mean wall top [mm]; Rf: valley-floor median minus thalweg [mm]; '
      'R90: floor 90th percentile minus thalweg [mm];')
print('  n: threads (prominence >= 2 mm); main: deepest thread: relief below the LOWER adjacent bar top (prominence) '
      '[mm], width at half relief [cm], width at the lower bar top [cm];')
print('  others: relief/width-at-half [mm/cm] of the other threads')
secs = [section(j) for j in np.where((x >= X0) & (x <= X1))[0][::int(round(DX_SEC/dxp))]]
rows = []
print(f'{"x":>6} {"y_th":>6} {"Vw":>6} {"Hw":>6} {"Hv":>6} {"Rf":>5} {"R90":>5} {"n":>2} {"Rmain":>6} {"Whalf":>6} {"Wbank":>6}  others')
for s in secs:
    m = s['main']
    zt_top = 0.5 * (s['z_ltop'] + s['z_rtop'])
    oth = ' '.join(f'{t["relief"]*1000:.1f}/{t["w_half"]*100:.1f}' for t in s['threads'] if t is not m)
    r = [s['x'], s['y_thal'], s['valley_w']*100, s['wall_h']*1000, (zt_top - s['z_thal'])*1000,
         (s['floor_med']-s['z_thal'])*1000, (s['floor_p90']-s['z_thal'])*1000, len(s['threads']),
         m['relief']*1000 if m else np.nan, m['w_half']*100 if m else np.nan, m['w_bank']*100 if m else np.nan]
    rows.append(r)
    print(f'{r[0]:6.3f} {r[1]:6.3f} {r[2]:6.1f} {r[3]:6.1f} {r[4]:6.1f} {r[5]:5.1f} {r[6]:5.1f} {r[7]:2d} '
          f'{r[8]:6.1f} {r[9]:6.1f} {r[10]:6.1f}  {oth}')
A = np.array(rows, dtype=float)
np.savetxt('scan_sections.csv', A, delimiter=',', fmt='%.5g',
           header='x_m,y_thalweg_m,valley_width_cm,wall_height_mm,relief_below_walltop_mm,floor_median_minus_thalweg_mm,'
                  'floor_p90_minus_thalweg_mm,n_threads,main_relief_mm,main_width_half_cm,main_width_bank_cm')
print('\nMEDIANS over sections (main-thread stats over sections that have a thread):')
names = ['valley width [cm]', 'wall height [mm]', 'thalweg below wall top [mm]', 'floor median - thalweg [mm]',
         'floor p90 - thalweg [mm]', 'n threads', 'main relief [mm]', 'main width at half relief [cm]',
         'main width at bar top [cm]']
for k, nme in zip(range(2, 11), names):
    col = A[:, k]; col = col[np.isfinite(col)]
    print(f'  {nme:32s} median {np.median(col):7.2f}  IQR {np.percentile(col,25):7.2f}-{np.percentile(col,75):7.2f}'
          f'  min {col.min():7.2f} max {col.max():7.2f}  (n {len(col)})')
print(f'  sections with no thread >= 2 mm: {np.sum(A[:,7]==0)} of {len(A)}')
print(f'  sections whose main thread has relief >= 5 mm: {np.sum(A[:,8]>=5)}; >= 10 mm: {np.sum(A[:,8]>=10)}')
print(f'  sections whose main thread is >= 3 cm wide at half relief: {np.sum(A[:,9]>=3)}; with relief >= 5 mm too: '
      f'{np.sum((A[:,9]>=3)&(A[:,8]>=5))}; with relief >= 10 mm too: {np.sum((A[:,9]>=3)&(A[:,8]>=10))}')
# pools: relief vs local slope
Sl_at = np.array([Sloc[np.argmin(np.abs(xc - s['x']))] for s in secs])
ok = np.isfinite(Sl_at) & np.isfinite(A[:, 8])
rho, p = spearmanr(A[ok, 8], Sl_at[ok])
print(f'POOLS? Spearman rank correlation of main-thread relief with local thalweg slope at the section: '
      f'rho = {rho:+.2f}, p = {p:.2f}, n = {ok.sum()}')

# ---------------- stage ----------------
print('\n' + '=' * 78)
print('STAGE that conveys Q in the section (water OFF in the scan: this is a computed bound, not a measured depth).')
print('  Water fills the connected part of the section (5 mm median) around the thalweg below stage eta; per-column')
print('  depth h_i = eta - z_i; Q = sum q_i dy. Laws: MS (Manning-Strickler, GRLP/W&S 2019 Eq. 10):')
print('  q = 8.1 (h/k_s)^(1/6) sqrt(g h S) h, k_s = 6.8 D or 2.5 D; LAM (laminar sheet): q = g S h^3 / (3 nu).')
print('  S = local thalweg slope along x over 5 cm divided by the reach sinuosity ("loc"), or the reach-mean')
print('  thalweg slope along the thread ("mean"); sections with loc S <= 0.005 (PROPOSED) skipped for "loc".')
print('  Outputs: hmax = eta - thalweg; W = wetted width; hbar = A/W; U = Q/A; Fr = U/sqrt(g hbar); Re = Q/(W nu);')
print('  tau* = hbar S/(R D); "spill" = 1 if eta is above the main thread\'s lower bar top (flow leaves the thread).')
sinu = L_path / L_str
S_mean = St / sinu

def conveyance(zs, k0, eta, S, law, ks=None):
    wet = zs < eta
    # connected component around k0
    l = k0
    while l > 0 and wet[l-1]:
        l -= 1
    r = k0
    while r < len(zs) - 1 and wet[r+1]:
        r += 1
    h = eta - zs[l:r+1]
    h = np.clip(h, 0, None)
    if law == 'MS':
        q = 8.1 * (np.maximum(h, 1e-12) / ks) ** (1/6) * np.sqrt(g * h * S) * h
    else:
        q = g * S * h ** 3 / (3 * nu)
    return q.sum() * dxp, h.sum() * dxp, (r - l + 1) * dxp

def solve(s, Q, S, law, ks=None):
    zs, k0 = s['zs'], s['k0']
    lo, hi = zs[k0], zs[k0] + 0.1
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if conveyance(zs, k0, mid, S, law, ks)[0] < Q:
            lo = mid
        else:
            hi = mid
    Qc, Aw, W = conveyance(zs, k0, hi, S, law, ks)
    hbar = Aw / W; U = Q / Aw
    m = s['main']
    spill = int(m is not None and hi > m['z'] + m['relief'])
    return dict(eta=hi, hmax=hi - zs[k0], W=W, hbar=hbar, U=U, Fr=U/np.sqrt(g*hbar), Re=Q/(W*nu),
                tau=hbar*S/(Rsub*D), spill=spill)

laws = [('MS6.8', 'MS', 6.8*D), ('MS2.5', 'MS', 2.5*D), ('LAM', 'LAM', None)]
stage_rows = []
for Q in Q_LIST:
    for sl in ['loc', 'mean']:
        for lname, law, ks in laws:
            res = []
            for s, Sl in zip(secs, Sl_at):
                S_use = S_mean if sl == 'mean' else (Sl / sinu if np.isfinite(Sl) else np.nan)
                if not np.isfinite(S_use) or S_use <= 0.005:
                    continue
                o = solve(s, Q, S_use, law, ks); o['x'] = s['x']; o['S'] = S_use
                res.append(o)
                stage_rows.append([Q*1e6, 0 if sl == 'loc' else 1, laws.index((lname, law, ks)), s['x'], S_use,
                                   o['hmax']*1000, o['W']*100, o['hbar']*1000, o['U'], o['Fr'], o['Re'], o['tau'], o['spill']])
            if not res:
                continue
            md = {k: np.median([o[k] for o in res]) for k in ['S', 'hmax', 'W', 'hbar', 'U', 'Fr', 'Re', 'tau']}
            print(f'  Q {Q*1e6:3.0f} mL/s  S {sl:4s} {lname:5s} n {len(res):2d}: median S {md["S"]:.4f}  hmax {md["hmax"]*1000:5.2f} mm  '
                  f'hbar {md["hbar"]*1000:5.2f} mm  W {md["W"]*100:5.1f} cm  U {md["U"]:.3f} m/s  Fr {md["Fr"]:.2f}  '
                  f'Re {md["Re"]:5.0f}  tau* {md["tau"]:.3f}  spill {sum(o["spill"] for o in res)}/{len(res)}')
np.savetxt('scan_stage.csv', np.array(stage_rows), delimiter=',', fmt='%.5g',
           header='Q_mLs,slope_mode(0=local,1=mean),law(0=MS6.8D,1=MS2.5D,2=laminar),x_m,S,hmax_mm,W_cm,hbar_mm,U_ms,Fr,Re,tau_star,spill')
print('\nPer-section stage table: scan_stage.csv; sections: scan_sections.csv')
# what would a 1 cm deep, >= 3 cm wide thread need?
print('\n' + '=' * 78)
print('CHECK: a rectangular thread 1 cm deep and 3-5 cm wide carrying 95 mL/s: U = Q/(b h); MS 6.8D slope for that U:')
for b in [0.03, 0.05]:
    U = 95e-6 / (b * 0.01)
    Sneed = (U / (8.1 * (0.01 / (6.8 * D)) ** (1/6))) ** 2 / (g * 0.01)
    print(f'  b {b*100:.0f} cm: U = {U:.3f} m/s, S needed (MS 6.8D) = {Sneed:.4f}')
