"""Thread life cycle in the Trento DEM series (Pandrin and Bertoldi, Zenodo 8014454), section by section.

Run:  /home/awickert/anaconda3/bin/python -I trento_tracks.py > trento_tracks.out
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from trento_check import load, ROOT, DT, DX, DY
import lifecycle as L
import analyze_tracks as A

SMOOTH = 3      # cells across (15 mm), PROPOSED
PROM = 3.0      # mm, PROPOSED: about 3 x the noise proxy (0.77-0.96 mm, trento_check.out)
MATCH = 0.5     # PROPOSED
ALONG, NSLOPE = 1.0, 4   # PROPOSED: along-stream chain within 1 width per 5 cm step, up to 4 sections (20 cm) each way
LMIN_LIST = [1, 6]       # sections; 6 = 30 cm (about 5 thread widths), PROPOSED: drop pits that are not channels

print('=' * 78)
print(__doc__)
print(f'Grid {DX:.0f} mm along x {DY:.0f} mm across; z in mm, detrended. SMOOTH {SMOOTH} cells, PROM {PROM} mm, '
      f'MATCH {MATCH}, ALONG {ALONG}, NSLOPE {NSLOPE} (all PROPOSED).')
print(L.__doc__); print(A.__doc__)
print(L.chain_filter.__doc__)
for LMIN in LMIN_LIST:
  print('\n' + '=' * 78)
  print(f'CHAIN FILTER: keep threads in downstream chains >= {LMIN} sections ({LMIN*DX/10:.0f} cm)')
  rows = []
  for q in ['0.7', '1.0', '1.5', '2.0']:
    Z = np.array([load(f'{ROOT}/Q={q}/survey_{i}.txt')[1] for i in range(10)])
    T = L.all_threads(Z, DY, SMOOTH, PROM, 60)
    T = L.chain_filter(T, ALONG, LMIN)
    L.local_slopes(T, DX, ALONG, NSLOPE)
    tr = L.link_time(T, MATCH)
    A.analyze(Z, T, tr, DT[q], DX, DY, SMOOTH, MATCH, f'Trento Q={q} L/s', rows)
  np.savetxt(os.path.join(HERE, f'trento_age_rows_L{LMIN}.csv'), np.array([r[1:] for r in rows], float), delimiter=',', fmt='%.5g',
             header='age_norm,width_mm,relief_mm,w_over_d,z_minus_meanbed_mm,S_minus_Sreach,relief_over_maxrelief,track_id ('
                    'runs in order 0.7,1.0,1.5,2.0; track_id is the index of the complete track within its run)')
