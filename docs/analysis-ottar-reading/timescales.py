#!/usr/bin/env python3
"""
Time scales implied by OTTAR (v0.7.0 code at /home/awickert/models/OTTAR),
computed by calling OTTAR's own methods. Read-only with respect to all sources.

Definitions (all mine, not the manuscript's):
  W(b,Q)   widening rate db/dt from RiverWidth.widen()            [m/s]
  Nb(b,Q)  narrowing rate from RiverWidth.narrow_bed_load()       [m/s]
  Ns(b,Q)  narrowing rate from RiverWidth.narrow_suspended_load() [m/s]
  F = W - Nb - Ns
  b_eq(Q)  root of F(b)=0 at steady Q (flux-balance equilibrium)
  b_thr(Q) width at which the controlling widening threshold is just met (W->0)
  T_lin    = -1/(dF/db) at b_eq  : e-folding time of small perturbations
  T_w_lin  = -1/(dW/db) at b_eq  : same, widening term alone
  T_n_turn = b_eq / N(b_eq)      : time to narrow by one channel width at the
                                   narrowing rate that holds at equilibrium
  t_widen  = time for b to go from 0.5 b_eq to 0.95 b_eq at steady Q (integral of db/F)
  t_narrow = time for b to go from 2 b_eq to 1.05 b_eq at steady Q (integral of db/(-F))
"""
import sys, warnings, copy
warnings.filterwarnings('ignore')
import matplotlib
matplotlib.use('Agg')
import numpy as np, pandas as pd, yaml
from scipy.optimize import brentq
from scipy.integrate import quad
sys.path.insert(0, '/home/awickert/models/OTTAR')
import ottar
print('ottar module:', ottar.__file__)

YR = 365.25 * 86400.
BASE = '/home/awickert/Dropbox/Papers/Submitted/ChannelWidth/Wickert2026-OTTAR-data-examples/'


class RW(ottar.RiverWidth):
    """Records the two narrowing components; otherwise OTTAR unchanged."""
    def narrow_bed_load(self):
        v = super().narrow_bed_load()
        self._nb = v
        return v
    def narrow_suspended_load(self):
        v = super().narrow_suspended_load()
        self._ns = v
        return v


def rates(rw, b, Q):
    """Rates in m/s at width b and discharge Q, via OTTAR's own methods."""
    rw.bi = b
    rw.hclass.set_b(b)
    rw.dt = 1.
    h = rw.hclass.depth_from_discharge(Q)
    rw.tau_bank = rw.rho * rw.g * h * rw.S / (1 + rw.Parker_epsilon)
    rw.h = h
    rw.compute__u_star__tau__K_Ey()
    rw.widen()
    coh = rw.db_widening_cohesive_control[-1]
    rw.narrow()
    return dict(W=rw.db_widening, Nb=rw._nb, Ns=rw._ns, h=h, tau_bank=rw.tau_bank,
                coh=coh, F=rw.db_widening - rw._nb - rw._ns)


def steady(rw, Q, label):
    F = lambda b: rates(rw, b, Q)['F']
    lo, hi = 0.05, 1e5
    if not (F(lo) > 0 and F(hi) < 0):
        print(f'  [{label}] Q={Q:.4g} m3/s: no sign change of F on [{lo},{hi}] m '
              f'(F(lo)={F(lo):.3g}, F(hi)={F(hi):.3g}); no unique b_eq')
        return
    beq = brentq(F, lo, hi, xtol=1e-9, rtol=1e-12)
    r = rates(rw, beq, Q)
    d = 1e-4 * beq
    dF = (F(beq + d) - F(beq - d)) / (2 * d)
    Wf = lambda b: rates(rw, b, Q)['W']
    dW = (Wf(beq + d) - Wf(beq - d)) / (2 * d)
    # threshold width: largest b with W>0
    try:
        bthr = brentq(lambda b: Wf(b) - 1e-30, beq, hi, xtol=1e-9)
    except Exception:
        bthr = np.nan
    N = r['Nb'] + r['Ns']
    tau_c_ctrl = rw.tau_crit if r['coh'] else rw.tau_crit_sed
    tw = quad(lambda b: 1. / F(b), 0.5 * beq, 0.95 * beq, limit=200)[0]
    tn = quad(lambda b: -1. / F(b), 1.05 * beq, 2 * beq, limit=200)[0]
    r2 = rates(rw, 2 * beq, Q)
    print(f'  [{label}] Q={Q:.4g} m3/s  b_eq={beq:.4g} m  b_thr={bthr:.4g} m  h={r["h"]:.4g} m '
          f'(h_banks={rw.h_banks})  tau_bank={r["tau_bank"]:.4g} Pa  '
          f'widening control={"cohesive" if r["coh"] else "noncohesive"} '
          f'(tau_c={tau_c_ctrl:.4g} Pa; tau_bank/tau_c={r["tau_bank"]/tau_c_ctrl:.4f})')
    print(f'      at b_eq: W=N={r["W"]*YR:.4g} m/yr; bed-load share of N={r["Nb"]/N if N else np.nan:.3g}; '
          f'T_lin={-1/dF/YR:.4g} yr; T_w_lin={-1/dW/YR:.4g} yr; T_n_turn=b_eq/N={beq/N/YR:.4g} yr')
    print(f'      at 2 b_eq: N={(r2["Nb"]+r2["Ns"])*YR:.4g} m/yr (bed-load share {r2["Nb"]/(r2["Nb"]+r2["Ns"]) if (r2["Nb"]+r2["Ns"]) else np.nan:.3g}), W={r2["W"]*YR:.3g} m/yr')
    print(f'      t_widen(0.5->0.95 b_eq)={tw/YR:.4g} yr = {tw/86400:.4g} d; '
          f't_narrow(2->1.05 b_eq)={tn/YR:.4g} yr; ratio t_narrow/t_widen={tn/tw:.4g}')
    return beq


def describe(rw):
    print(f'  inputs: S={rw.S}, h_banks={rw.h_banks} m, D={rw.D} m, tau_crit(cohesive)={rw.tau_crit} Pa, '
          f'tau_crit_sed={getattr(rw,"tau_crit_sed",None)} Pa, k_d={rw.k_d}, k_E={rw.k_E}, '
          f'f_stickiness={rw.f_stickiness}, k_n_noncohesive={rw.k_n_noncohesive}, '
          f'epsilon={rw.Parker_epsilon}, porosity={rw.porosity}, n_ch={rw.channel_n}, '
          f'k_fp={rw.fp_k}, P_fp={rw.fp_P}, use_Rh={rw.use_Rh}')


def Q_bankfull(rw, b):
    hb = rw.h_banks
    r = hb * b / (2 * hb + b) if rw.use_Rh else hb
    return b / rw.channel_n * r**(5/3.) * rw.S**0.5


# ---------------------------------------------------------------- field cases
cases = [
    ('Minnesota River near Jordan', 'Minnesota/run.197'),
    ('Cannon River at Welch', 'Cannon/run.360'),
    ('Green River at Fort Bottom', 'Green/run.181'),
    ('Diamond Fork above Motherlode', 'DiamondFork/run.1164'),
]

for name, d in cases:
    print('\n' + '=' * 100)
    print(name, '--', BASE + d)
    cfg = yaml.safe_load(open(BASE + d + '/config.yaml'))
    cfg['streamflow']['filename'] = BASE + d + '/' + cfg['streamflow']['filename']
    cfg['widthdata']['filename'] = ''       # observations not needed
    cfg['widthdata'].setdefault('width_column_name', None)
    cfg['widthdata'].setdefault('widtherror_column_name', None)
    for k in cfg['plotting']:
        cfg['plotting'][k] = None
    cfg['output']['output_csv_filename'] = None
    # Dakota best fit
    p = {}
    for ln in open(BASE + d + '/params.in'):
        s = ln.split()
        if len(s) == 2 and s[1] in ('b0', 'tau_crit', 'log__k_d', 'log__k_E',
                                    'log__f_stickiness', 'log__k_n_noncohesive'):
            p[s[1]] = float(s[0])
    print('  Dakota params.in:', p)

    def make():
        rw = RW(copy.deepcopy(cfg))
        rw.initialize()
        rw.set_initial_width(p['b0'])
        rw.set_tau_crit_cohesive(p['tau_crit'])
        rw.set_cohesive_detachment_coefficient(10**p['log__k_d'])
        rw.set_noncohesive_entrainment_coefficient(10**p['log__k_E'])
        rw.set_coehsive_bank_stickiness(10**p['log__f_stickiness'])
        rw.set_noncohesive_narrowing_coefficient(10**p['log__k_n_noncohesive'])
        return rw

    # ---- (1) full hydrograph run, as calibrated
    rw = make()
    describe(rw)
    Qarr = np.array(rw.Q, float)
    nb, ns, coh = [np.nan], [np.nan], []
    for i in range(1, len(rw.t)):
        dt = (rw.t[i] - rw.t[i - 1]).total_seconds()
        rw.update__simple_time_step(dt, rw.Q[i])
        nb.append(rw._nb); ns.append(rw._ns)
    b = np.array(rw.b); w = np.array(rw.db_widening_series)
    nb = np.array(nb); ns = np.array(ns)
    coh = np.array(rw.db_widening_cohesive_control[1:], dtype=bool)
    years = (rw.t[-1] - rw.t[0]).total_seconds() / YR
    Wtot, Nbtot, Nstot = np.nansum(w), np.nansum(nb), np.nansum(ns)
    print(f'  hydrograph: {rw.t[0].date()} to {rw.t[-1].date()} = {years:.2f} yr, {len(rw.t)} records; '
          f'Q mean={np.nanmean(Qarr):.4g}, median={np.nanmedian(Qarr):.4g}, 99th pct={np.nanpercentile(Qarr,99):.4g}, max={np.nanmax(Qarr):.4g} m3/s')
    print(f'  width: b0={b[0]:.2f}, final={b[-1]:.2f}, time-mean={b.mean():.2f}, min={b.min():.2f}, max={b.max():.2f} m')
    print(f'  gross widening total={Wtot:.3f} m ({Wtot/years:.4g} m/yr); gross narrowing total={Nbtot+Nstot:.3f} m '
          f'({(Nbtot+Nstot)/years:.4g} m/yr) of which bed load {Nbtot:.3f} m, suspended {Nstot:.3f} m')
    wpos = w[1:] > 0
    print(f'  fraction of time steps with widening>0: {wpos.mean():.4f}; with bed-load narrowing>0: {(nb[1:]>0).mean():.4f}; '
          f'with suspended narrowing>0: {(ns[1:]>0).mean():.4f}')
    if wpos.any():
        print(f'  of widening steps, fraction limited by cohesive law: {coh[wpos].mean():.3f}; '
              f'mean widening rate while widening: {w[1:][wpos].sum()/ (wpos.sum()*86400.) * YR:.4g} m/yr (daily steps assumed 86400 s)')
    Tn = b.mean() / ((Nbtot + Nstot) / years) if (Nbtot + Nstot) > 0 else np.inf
    Tw = b.mean() / (Wtot / years) if Wtot > 0 else np.inf
    print(f'  HYDROGRAPH-AVERAGED TURNOVER TIMES: mean b / mean gross narrowing rate = {Tn:.4g} yr; '
          f'mean b / mean gross widening rate = {Tw:.4g} yr; ratio (widening time / narrowing time) = {Tw/Tn:.4g}')

    # ---- (2) steady-discharge analysis
    rw2 = make()
    Qbf = Q_bankfull(rw2, p['b0'])
    print(f'  reference discharges (my choice): hydrograph mean; hydrograph 99th percentile; in-channel bankfull Q at b0 = {Qbf:.4g} m3/s')
    for lab, Qr in (('mean Q', np.nanmean(Qarr)), ('Q99', np.nanpercentile(Qarr, 99)), ('Q_bankfull(b0)', Qbf)):
        steady(rw2, Qr, lab)

# ------------------------------------------------------------- schematic cases
print('\n' + '=' * 100)
print('Schematic gravel example: manuscript Fig. "Width_Feedbacks_Response_Equilibrium" '
      '(Wickert2026-OTTAR-plots/gravel_2x_equilibrium_202212__with_cohesion.py)')
rw = RW(h_banks=1., S=1E-2, tau_crit=5, k_d=1E-3, k_E=8E-3, b0=4., f_stickiness=5E-3,
        k_n_noncohesive=5E-3, D=0.06)
rw.initialize_flow_calculations(0.025, 100, 1.75, use_Rh=True)
describe(rw)
for Qr in (12., 20., 10.):
    steady(rw, Qr, 'script Q')
    print(f'      OTTAR get_equilibriumWidth-style Parker threshold width (code L320-324 formula): '
          f'{0.17/(rw.g**.5*((rw.rho_s-rw.rho)/rw.rho)**(5/3.)*(1+rw.Parker_epsilon)**(5/3.)*rw.tau_star_crit_sed**(5/3.))*Qr*rw.S**(7/6.)/rw.D**1.5:.4g} m')

print('\n' + '=' * 100)
print('Schematic sand example: ChannelWidth/sand_2x_equilibrium_2026.py')
rw = RW(h_banks=1., S=5E-3, tau_crit=8, k_d=2E-6, b0=4., k_n_noncohesive=2E-3,
        f_stickiness=1.05, D=1E-3)
rw.initialize_flow_calculations(0.03, 180, 1.5, use_Rh=True)
describe(rw)
for Qr in (12., 20., 10.):
    steady(rw, Qr, 'script Q')

print('\n' + '=' * 100)
print('OTTAR examples/MinnesotaJordan/config.yaml values (uncalibrated example), steady Q only')
rw = RW(h_banks=5.8, S=1E-4, tau_crit=5, k_d=2E-6, k_E=0.4, b0=65., f_stickiness=1E-2,
        k_n_noncohesive=2E-5, D=0.25E-3)
rw.initialize_flow_calculations(0.034, 138, 1.62, 0.47, True)
describe(rw)
for Qr in (150., 600., 1500.):
    steady(rw, Qr, 'Q chosen by me')

# ------------------------------------------------- code vs manuscript widening
print('\n' + '=' * 100)
print('Noncohesive widening: code vs manuscript Eq. 12 (h<h_banks), D=0.027 m, k_E=1, tau*_bank - tau*_c = 0.01, h/h_banks=1')
D = 0.027; R = 1.65; g = 9.807
t_code = 10.6 * (D / R * g)**.5
t_ms = 10.6 * (D / (R * g))**.5
print(f'  code t_flight (L433-435) = {t_code:.5g} ; manuscript Delta t_m = {t_ms:.5g} s ; ratio = {t_code/t_ms:.5g}')
e_code = 3.6 * 0.01 * D / t_code / (1 - 0.35)
e_ms = 3.6 * 0.01 * D / t_ms
print(f'  one-bank erosion rate: code {e_code:.5g} m/s ; manuscript {e_ms:.5g} m/s ; code/manuscript = {e_code/e_ms:.5g}')
