#!/usr/bin/env python3
"""
Step-response experiment with OTTAR's own code and the calibrated (Dakota best-fit)
parameters. MY experiment design, patterned on the manuscript's Green River loop figure
(hydrograph repeated until width is statistically stationary):
  (1) spin-up: repeat the full gauged hydrograph NSPIN times from the calibrated b0;
  (2) from the spun-up width, repeat the hydrograph with every discharge multiplied by
      FACTOR (2 = widening test; 0.5 = narrowing test) NRUN times.
Reported: mean width of each repeat ("loop"), and t63 = first time the 1-yr running-mean
width has covered 63.2 % of the change from the spun-up loop mean to the last-loop mean.
FACTOR, NSPIN, NRUN and the 63.2 % criterion are my choices, not the manuscript's.
Also: bed-load narrowing identity check and widening rates just inside the threshold width.
"""
import sys, warnings, copy, io, contextlib, time
warnings.filterwarnings('ignore')
import matplotlib
matplotlib.use('Agg')
import numpy as np, pandas as pd, yaml
sys.path.insert(0, '/home/awickert/models/OTTAR')
import ottar

YR = 365.25 * 86400.
BASE = '/home/awickert/Dropbox/Papers/Submitted/ChannelWidth/Wickert2026-OTTAR-data-examples/'
cases = [('Minnesota River near Jordan', 'Minnesota/run.197'),
         ('Cannon River at Welch', 'Cannon/run.360'),
         ('Green River at Fort Bottom', 'Green/run.181'),
         ('Diamond Fork above Motherlode', 'DiamondFork/run.1164')]


def make(d):
    cfg = yaml.safe_load(open(BASE + d + '/config.yaml'))
    cfg['streamflow']['filename'] = BASE + d + '/' + cfg['streamflow']['filename']
    cfg['widthdata']['filename'] = ''
    cfg['widthdata'].setdefault('width_column_name', None)
    cfg['widthdata'].setdefault('widtherror_column_name', None)
    for k in cfg['plotting']:
        cfg['plotting'][k] = None
    cfg['output']['output_csv_filename'] = None
    p = {}
    for ln in open(BASE + d + '/params.in'):
        s = ln.split()
        if len(s) == 2 and (s[1] in ('b0', 'tau_crit') or s[1].startswith('log__')):
            p[s[1]] = float(s[0])
    with contextlib.redirect_stdout(io.StringIO()):
        rw = ottar.RiverWidth(cfg)
        rw.initialize()
    rw.set_initial_width(p['b0'])
    rw.set_tau_crit_cohesive(p['tau_crit'])
    rw.set_cohesive_detachment_coefficient(10**p['log__k_d'])
    rw.set_noncohesive_entrainment_coefficient(10**p['log__k_E'])
    rw.set_coehsive_bank_stickiness(10**p['log__f_stickiness'])
    rw.set_noncohesive_narrowing_coefficient(10**p['log__k_n_noncohesive'])
    return rw


def loop(rw, Q, dts, factor):
    """One pass through the hydrograph; returns width after every step."""
    n0 = len(rw.b)
    with contextlib.redirect_stdout(io.StringIO()):
        for q, dt in zip(Q, dts):
            rw.update__simple_time_step(dt, q * factor)
    return np.array(rw.b[n0:])


for name, d in cases:
    t0 = time.time()
    rw = make(d)
    t = pd.DatetimeIndex(rw.t)
    Q = np.nan_to_num(np.array(rw.Q, float))[1:]
    dts = np.diff(t).astype('timedelta64[s]').astype(float)
    Lyr = dts.sum() / YR
    NSPIN = max(3, int(np.ceil(250. / Lyr)))
    NRUN = max(4, int(np.ceil(400. / Lyr)))
    print('\n' + '=' * 96)
    print(f'{name}: hydrograph length {Lyr:.2f} yr; NSPIN={NSPIN}, NRUN={NRUN}; b0={rw.b[0]:.2f} m')
    spin = [loop(rw, Q, dts, 1.0).mean() for _ in range(NSPIN)]
    print('  spin-up loop-mean widths [m]:', ' '.join(f'{x:.2f}' for x in spin))
    b_start_state = list(rw.b[-1:])
    for factor in (2.0, 0.5):
        rw.b = list(b_start_state)
        series, means = [], []
        for _ in range(NRUN):
            s = loop(rw, Q, dts, factor)
            series.append(s); means.append(s.mean())
        series = np.concatenate(series)
        tt = np.cumsum(np.tile(dts, NRUN)) / YR
        binf = means[-1]
        b0 = spin[-1]
        conv = abs(means[-1] - means[-2]) / max(abs(binf - b0), 1e-12)
        # 1-yr running mean
        nwin = int(round(365.25 * 86400 / np.median(dts)))
        run = pd.Series(series).rolling(nwin, min_periods=nwin).mean().values
        target = b0 + 0.632 * (binf - b0)
        hit = np.where((run - target) * np.sign(binf - b0) >= 0)[0]
        t63 = tt[hit[0]] if len(hit) else np.nan
        print(f'  Q x {factor}: loop-mean widths [m]: ' + ' '.join(f'{x:.2f}' for x in means))
        print(f'     spun-up mean {b0:.2f} m -> last-loop mean {binf:.2f} m; '
              f'(last - previous loop mean)/(total change) = {conv:.3f}; '
              f't63 (1-yr running mean reaches 63.2 % of change) = {t63:.3g} yr')
    print(f'  [{time.time()-t0:.0f} s]')

# --------------------------------------------------------------------------
print('\n' + '=' * 96)
print('Identity check, bed-load narrowing (Green River best fit, b=120 m, Q=154 m3/s):')
rw = make('Green/run.181')
b, Qr = 120., 154.
rw.bi = b; rw.hclass.set_b(b); rw.dt = 1.
h = rw.hclass.depth_from_discharge(Qr)
rw.tau_bank = rw.rho * rw.g * h * rw.S / (1 + rw.Parker_epsilon); rw.h = h
rw.compute__u_star__tau__K_Ey()
code = rw.narrow_bed_load()
R = (rw.rho_s - rw.rho) / rw.rho


def qsx(ts):
    """Downstream bed-load flux per unit width built from the manuscript's Eqs 27, 28 and the
    (2/3) D layer thickness of Eq 26: u_sb * c_sb * (2/3) D, with c_sb capped at 1."""
    if ts <= rw.tau_star_crit_sed:
        return 0.
    u = 4.4 * (R * rw.g * rw.D)**.5 * (ts**.5 - rw.tau_star_crit_sed**.5 + 0.025)
    c = min(3.6 * (ts - rw.tau_star_crit_sed), 1.)
    return u * c * (2 / 3.) * rw.D


dq = qsx(rw.tau_star_bed) - qsx(rw.tau_star_bank)
mine = rw.k_n_noncohesive * dq / (4 * (1 - rw.porosity) * rw.h_banks)
print(f'  inputs: h={h:.4f} m, tau*_bed={rw.tau_star_bed:.4f}, tau*_bank={rw.tau_star_bank:.4f}, tau*_c={rw.tau_star_crit_sed}, '
      f'k_n={rw.k_n_noncohesive:.5g}, porosity={rw.porosity}, h_banks={rw.h_banks}')
print(f'  q_sx(bed)={qsx(rw.tau_star_bed):.5g} m2/s, q_sx(bank)={qsx(rw.tau_star_bank):.5g} m2/s, difference={dq:.5g} m2/s')
print(f'  OTTAR narrow_bed_load() = {code:.6g} m/s ; k_n*dq/(4(1-lambda)h_banks) = {mine:.6g} m/s ; ratio = {code/mine:.6f}')
print(f'  => T_n = b/|db/dt| = 4(1-lambda) b h_banks/(k_n dq) = {b/code/YR:.4g} yr')

print('\nWidening rate just inside the threshold width at steady Q (OTTAR widen(), calibrated values):')
from scipy.optimize import brentq
for name, d in cases:
    rw = make(d)
    Qs = np.nan_to_num(np.array(rw.Q, float))
    for lab, Qr in (('mean Q', Qs.mean()), ('Q99', np.percentile(Qs, 99))):
        def W(b):
            rw.bi = b; rw.hclass.set_b(b); rw.dt = 1.
            h = rw.hclass.depth_from_discharge(Qr)
            rw.tau_bank = rw.rho * rw.g * h * rw.S / (1 + rw.Parker_epsilon); rw.h = h
            rw.compute__u_star__tau__K_Ey(); rw.widen()
            return rw.db_widening, rw.db_widening_cohesive_control[-1]
        if W(0.05)[0] <= 0:
            print(f'  {name}, {lab}={Qr:.4g}: no widening at any width (stress never exceeds thresholds)')
            continue
        bthr = brentq(lambda b: W(b)[0] - 1e-30, 0.05, 1e5, xtol=1e-9)
        out = []
        for f in (0.5, 0.9, 0.99, 0.999):
            w, c = W(f * bthr)
            out.append(f'{f} b_thr: {w*YR:.4g} m/yr ({"coh" if c else "noncoh"}-limited)')
        print(f'  {name}, {lab}={Qr:.4g} m3/s, b_thr={bthr:.4g} m: ' + '; '.join(out))
