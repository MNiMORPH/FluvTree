"""Initial state on the Moose Lake-Kettle segment and the St. Croix junction: z, floor, cover, face slope, regime,
capacity, and the Picard iterate-0 result."""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from real_case import build
sv, rn, S, names, idx = build()
z0 = np.concatenate(sv._pull_z()); fl = sv._read_floor()
Sf, Bv = sv._face_slope_width(z0); c = sv.closure
mk = np.nonzero(names == 'moose_lake_kettle[0]')[0]
print('segments:', sorted(set(names)))
print('Kettle nodes', len(mk), 'x range km', rn.get_segment_field([s['id'] for s in S if s['name']=='moose_lake_kettle[0]'][0],'x')[[0,-1]]/1e3)
print('Q on Kettle', sv._fQ[np.isin(sv._fu, mk)][:2])
print(' node      z   floor  cover |  S_down     b_thr/Bv  Qs_down(m3/s)')
for g in mk[40:]:
    f = np.nonzero(sv._fu == g)[0][0]
    Q = sv._fQ[f]
    Qs = c.sediment_discharge_capped(Q, max(Sf[f], 0), Bv[f]) if Sf[f] > 0 else 0.0
    print(f'{idx[g]:5d} {z0[g]:7.2f} {fl[g]:7.2f} {z0[g]-fl[g]:6.2f} | {Sf[f]:+.5f} {c.channel_width(Q, abs(Sf[f]))/Bv[f]:9.2f} {Qs:10.3f}  -> node {names[sv._fd[f]]} {idx[sv._fd[f]]}')
