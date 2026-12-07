"""Forcing of run UC1_C1_SF_02 (Johannot & Recking 2026, doi:10.57745/QM4ZOO) from its 1-s log, and
the grain size of the sediment caught at the outlet (Metadata_Msout_TransportedGSD.txt).

Log columns (ESSD preprint essd-2026-197, Sect. 3.1.1): date, time, Q operated [L/s], Q measured
(electromagnetic flowmeter) [L/s], Qs_in [g/s]; the 6th column is not named there; it looks like the
outlet force-sensor tension [V] (Sect. 3.5: 'tension in V at 1 s'), UNVERIFIED.
Channel discharge for SF runs = Q_in - 0.027 L/s (preprint Sect. 3.1.2, groundwater loss).
Run: /home/awickert/anaconda3/bin/python -I forcing.py > forcing.out
"""
import numpy as np
from datetime import datetime

LOG = 'data/raw/UC1_C1_SF_02.txt'
GSD = 'data/raw/Metadata_Msout_TransportedGSD.txt'
print(__doc__)
t, qop, qm, qs, v6 = [], [], [], [], []
for line in open(LOG):
    p = line.split()
    if len(p) < 6:
        continue
    t.append(datetime.strptime(p[0] + ' ' + p[1], '%d/%m/%Y %H:%M:%S'))
    qop.append(float(p[2])); qm.append(float(p[3])); qs.append(float(p[4])); v6.append(float(p[5]))
t0 = t[0]
ts = np.array([(a - t0).total_seconds() for a in t])
qop, qm, qs, v6 = map(np.array, (qop, qm, qs, v6))
print('rows %d, %s to %s (%.0f s wall clock)' % (len(ts), t[0], t[-1], ts[-1]))
on = qop > 0
# segments of flow
edges = np.flatnonzero(np.diff(on.astype(int)))
starts = list(np.flatnonzero(np.diff(on.astype(int)) == 1) + 1)
ends = list(np.flatnonzero(np.diff(on.astype(int)) == -1) + 1)
if on[0]:
    starts = [0] + starts
if on[-1]:
    ends = ends + [len(on)]
print('\nFLOW SEGMENTS (operated Q > 0); between segments the flow was stopped for the dry survey')
tcum = 0.0
seg_rows = []
for k, (a, b) in enumerate(zip(starts, ends)):
    dur = ts[b - 1] - ts[a] + 1
    m = qm[a:b]
    print('  seg %d: %s to %s, %5.1f min of flow (cumulative %5.1f to %5.1f min); Q_op %.2f-%.2f L/s; '
          'Q_meas median %.3f, 5th-95th pct %.3f-%.3f, max %.3f L/s; Qs_in max %.2f g/s' % (
              k + 1, t[a].strftime('%H:%M:%S'), t[b - 1].strftime('%H:%M:%S'), dur / 60, tcum / 60, (tcum + dur) / 60,
              qop[a:b].min(), qop[a:b].max(), np.median(m), *np.percentile(m, [5, 95]), m.max(), qs[a:b].max()))
    seg_rows.append((k + 1, tcum, tcum + dur, np.median(m)))
    tcum += dur
# operated hydrograph in steps
print('\nOPERATED HYDROGRAPH: each step of Q_op with its flow-time span [min] and median measured Q [L/s]')
cum = np.cumsum(on) / 60.0
chg = np.flatnonzero(np.diff(qop) != 0) + 1
bounds = [0] + list(chg) + [len(qop)]
for a, b in zip(bounds[:-1], bounds[1:]):
    if qop[a] == 0:
        continue
    print('  Q_op %.2f L/s: flow time %5.1f-%5.1f min, Q_meas median %.3f L/s' % (qop[a], cum[a], cum[b - 1], np.median(qm[a:b])))
print('\nRUN TOTALS: flow time %.1f min; Q_meas over flow time: mean %.3f, max %.3f L/s; time-mean channel Q (minus 0.027) %.3f L/s;'
      ' Qs_in total %.1f g' % (on.sum() / 60, qm[on].mean(), qm[on].max(), qm[on].mean() - 0.027, qs.sum()))
np.savetxt('forcing_segments.csv', np.array(seg_rows), delimiter=',', fmt='%.4g',
           header='segment,flow_time_start_s,flow_time_end_s,Q_meas_median_Ls')

# ---- grain size of the outlet catch ----
print('\nOUTLET GRAIN SIZE (sieved sample of the sediment caught at the outlet in each hour; classes are the sieve the mass was'
      ' retained on: 5.6, 2.8, 2, 1.4, 1, 0.71, 0.355 mm and pan < 0.355 mm). Percentiles by log-linear interpolation of the'
      ' cumulative percent finer between sieve sizes. This is TRANSPORTED sediment, not the bed surface.')
sieves = np.array([5.6, 2.8, 2, 1.4, 1, 0.71, 0.355])
allm = np.zeros(8)
for line in open(GSD):
    p = line.rstrip('\n').split('\t')
    name = [x for x in p if x.startswith('UC1_C1_SF_02')]
    if not name:
        continue
    i = p.index(name[0])
    vals = [float(x) for x in p[i + 2:i + 10]]
    m = np.array(vals)
    allm += m
    ms = p[i + 1]
    def pct(mm):
        # percent finer than each sieve: mass on smaller sieves + pan
        fin = np.array([mm[k + 1:].sum() for k in range(7)]) / mm.sum() * 100
        out = {}
        for q in (16, 50, 84):
            out[q] = 2 ** np.interp(q, fin[::-1], np.log2(sieves[::-1]))
        return fin, out
    fin, o = pct(m)
    print('  %s: Ms out %s kg; sample %.1f g; %% finer than 2.8/2/1.4/1/0.71/0.355 mm: %s; D16 %.2f D50 %.2f D84 %.2f mm' % (
        name[0], ms, m.sum(), ' '.join('%.0f' % f for f in fin[1:]), o[16], o[50], o[84]))
fin, o = pct(allm)
print('  ALL FOUR HOURS pooled by sample mass: D16 %.2f D50 %.2f D84 %.2f mm' % (o[16], o[50], o[84]))
