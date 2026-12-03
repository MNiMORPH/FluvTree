"""Energy balance read back from HEC-RAS's own output, between each pair of
neighboring sections, for the runs of run_hecras_cases.py.

Columns (all from the HDF results of RasSteady, US units as computed):
  max|dE - hf| [ft]: largest over the reach of (energy grade upstream - energy grade
      downstream) - L * ((Q1 + Q2) / (K1 + K2))^2, with L the reach length between
      the sections and K the total conveyance HEC-RAS reports ("average conveyance"
      friction slope, its default).  It is what is left for contraction/expansion
      loss and for the standard-step convergence error.
  max|d(hv)| [ft]: largest change of alpha V^2 / 2g between neighbors; a loss
      coefficient C would add C * |d(hv)| to the column before.
  alpha min, max: HEC-RAS's velocity-distribution coefficient over the reach.
Run: /home/awickert/anaconda3/envs/gom-data/bin/python check_hecras_energy.py
"""
import os

import h5py
import numpy as np

print(__doc__)
K = "Results/Steady/Output/Output Blocks/Base Output/Steady Profiles/Cross Sections/"
W = os.path.expanduser("~/models/HEC-RAS/work/cases")
G = 32.174                                   # ft/s2
print(f"{'run':>22} {'profile':>20} {'max|dE-hf| [ft]':>16} {'max|d(hv)| [ft]':>16} {'alpha min':>10} {'alpha max':>10}")
for dx in (2000, 1000, 500, 100):
    d = f"dx{dx}_hec_default"
    with h5py.File(os.path.join(W, d, "case.p01.tmp.hdf"), "r") as f:
        A = lambda k: f[K + "Additional Variables/" + k][:].astype(float)
        EG = f[K + "Energy Grade"][:].astype(float); Q = f[K + "Flow"][:].astype(float)
        Kt = A("Conveyance Total"); V = A("Velocity Total"); al = A("Alpha")
        names = [s.decode().strip() for s in f[K.replace("Cross Sections/", "Profile Names")][:]]
    L = dx / 0.3048
    hf = L * ((Q[:, :-1] + Q[:, 1:]) / (Kt[:, :-1] + Kt[:, 1:])) ** 2
    r = (EG[:, :-1] - EG[:, 1:]) - hf
    dhv = np.abs(np.diff(al * V ** 2 / (2 * G), axis=1))
    for p, nm in enumerate(names):
        print(f"{d:>22} {nm:>20} {np.abs(r[p]).max():16.2e} {dhv[p].max():16.2e} {al[p].min():10.4f} {al[p].max():10.4f}")
