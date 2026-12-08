"""A face's loads three ways. Gravel fill case as fill_through_probe.py (no
relief), the solver's stepping to the years given. For the faces below cells 0
to 5, channel load | floodplain load [m3/s] by:
  (a) the section of mean geometry at the face's energy slope (the solver now);
  (b) the mean of the two cells' own sections, each carrying the discharge at the
      face's energy slope (AW, 2026-11-29: mean of the capacities);
  (c) the mean of the two cells' sections as they are at their centers (each at
      its own depth and friction slope);
  (up) the section of the cell above alone, at the face's energy slope.
Also the bank height and width of the cells.
Run: PYTHONPATH=../../src python face_mean_capacity_probe.py 1 30"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-gravel-threshold')
from fill_through_probe import make, YR
warnings.simplefilter("ignore"); print(__doc__)
s = make(); t = 0
for T in [int(a) for a in sys.argv[1:]]:
    s.evolve(nt=T - t, dt=YR); t = T
    H = s.z_f - s.z_t; sec = s._section(s.h, H, s.b)
    i, dn = s._inn, s._down[s._inn]; Sf = s._face_slope(s.z_t, sec)
    fa, _ = s._faces(s.h, H, s.b, sec, Sf)
    def own(j):
        h = s._face_depth(H[j], s.b[j], s._Bn[j], s._Qn[i], Sf, s.h[j])
        return s._section(h, H[j], s.b[j], s._Qn[i], s._Bn[j])
    up, lo = own(i), own(dn)
    print("\nt = %d yr; supply %.5f m3/s; cells without a channel: %s" % (t, s._supply.sum(), np.flatnonzero(s._closed).tolist()))
    print("cells 0 to 6: bank height " + " ".join("%.3f" % x for x in H[:7]) + " | width " + " ".join("%.1f" % x for x in s.b[:7]))
    print("face  slope    (a) mean geometry      (b) mean capacity, face slope  (c) mean of centers        (up) cell above")
    for k in range(6):
        j, d = i[k], dn[k]
        print("%3d  %.5f  %.5f | %.5f    %.5f | %.5f            %.5f | %.5f        %.5f | %.5f" % (
            j, Sf[k], fa["Qc"][j], fa["Qf"][j], 0.5 * (up["Qc"][k] + lo["Qc"][k]), 0.5 * (up["Qf"][k] + lo["Qf"][k]),
            0.5 * (sec["Qc"][j] + sec["Qc"][d]), 0.5 * (sec["Qf"][j] + sec["Qf"][d]), up["Qc"][k], up["Qf"][k]))
