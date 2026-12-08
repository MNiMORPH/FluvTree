"""SMOKE TEST, not a benchmark: does one-dimensional morphology run in this D-Flow FM build?

A short straight channel (L = 20 km, nodes every 200 m), the same kind of section as
delft_cases.py (rectangular channel b = 100 m, bank 4.0 m, flat floodplain to B = 1000 m,
type zwRiver), Manning n = 0.03, bed slope 2e-4, constant Q = 500 m3/s, downstream water
level held 2 m above the bank top of the outlet section (a backwater).  Sediment: one
bed-load fraction, D50 = 0.5 mm, Engelund-Hansen (TraFrm = 1), MorFac = 100, ACal = 1 (the formula's
calibration factor, 1 = as published), bed updated after 1 day; boundary bed conditions left at the defaults;
one cross-section definition per node (required for 1D morphology).  All numbers here are arbitrary
choices for a smoke test (they are not FluvTree's sand case).

Prints, from the map file: the bed level (mesh1d_mor_bl) at the start and at the end
at every 2 km, and the largest rise and fall.  Run: python delft_morphology_smoke.py   (add `extract` to reread an existing run)
"""
import os, shutil, subprocess, sys
import numpy as np, netCDF4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import delft_cases as dc

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.expanduser("~/models/Delft3D-install/bin/run_dflowfm.sh")
L, DX, b, bank, B, n, S, Q = 20000.0, 200.0, 100.0, 4.0, 1000.0, 0.03, 2e-4, 500.0
TSTOP, MORFAC = 5 * 86400.0, 100.0
wd = os.path.join(HERE, "work_delft_morphology_smoke")
g = dict(x_bl=L, b=b, B=B, bank=bank, Q=Q, manning_n=n, z_t=[S * L - bank], z_bl_floodplain=0.0,
         level_bl=0.0 + 2.0)
if "extract" not in sys.argv[1:]:
    dc.DX, dc.TSTOP, dc.MAPINT = DX, TSTOP, 86400.0
    dc.write_case(g, wd)
    w = lambda name, text: open(os.path.join(wd, name), "w").write(text)
    # D-Flow FM: "A unique cross section definition is needed at every grid point for morphological
    # updating" (first run of this script).  One definition and one location per node:
    xs = np.linspace(0.0, L, int(round(L / DX)) + 1)
    defs, locs = ["[General]\n    fileVersion = 3.00\n    fileType    = crossDef\n"], ["[General]\n    fileVersion = 3.00\n    fileType    = crossLoc\n"]
    for k, xk in enumerate(xs):
        defs.append(f"""
    [Definition]
        id          = def_{k}
        type        = zwRiver
        thalweg     = 0.0
        numLevels   = 3
        levels      = 0.0 {bank:.10f} {bank + dc.EPS:.10f}
        flowWidths  = {b:.10f} {b:.10f} {B:.10f}
        totalWidths = {b:.10f} {b:.10f} {B:.10f}
        mainWidth   = {b:.10f}
        fp1Width    = {B - b:.10f}
        fp2Width    = 0.0
        frictionIds = Main;FloodPlain1
    """)
        locs.append(f"""
    [CrossSection]
        id           = cs_{k}
        branchId     = river
        chainage     = {xk:.4f}
        shift        = {S * L - bank - S * xk:.10f}
        definitionId = def_{k}
    """)
    w("crsdef.ini", "".join(defs)); w("crsloc.ini", "".join(locs))
    w("sand.sed", """[SedimentFileInformation]
       FileVersion      = 02.00
    [SedimentOverall]
       Cref             = 1.6e3
    [Sediment]
       Name             = #sand#
       SedTyp           = bedload
       RhoSol           = 2650.
       SedDia           = 5.0e-4
       CDryB            = 1600.
       IniSedThick      = 20.
       TraFrm           = 1
       ACal             = 1.0
    """)
    w("river.mor", f"""[MorphologyFileInformation]
       FileVersion      = 02.00
    [Morphology]
       MorFac           = {MORFAC}
       MorStt           = 86400.
       BedUpd           = true
       MorUpd           = true
    """)
    s = open(os.path.join(wd, "river.mdu")).read()
    s = s.replace("[time]", "[sediment]\nSedimentmodelnr         = 4\nSedFile                 = sand.sed\nMorFile                 = river.mor\n\n[time]")
    open(os.path.join(wd, "river.mdu"), "w").write(s)
    print(__doc__)
    r = subprocess.run([EXE, "--autostartstop", "river.mdu"], cwd=wd, stdout=open(os.path.join(wd, "run.log"), "w"),
                       stderr=subprocess.STDOUT, timeout=3600)
    print("dflowfm exit code", r.returncode, "; log", os.path.join(wd, "run.log"))
else:
    print(__doc__)
d = netCDF4.Dataset(os.path.join(wd, "output", "river_map.nc"))
x = d["mesh1d_node_offset"][:]; t = d["time"][:]
bl = d["mesh1d_mor_bl"][:]  # time-varying bed level (mesh1d_flowelem_bl is the initial one)
print("map variables with 'mor' or 'sb' or 'bl':", [v for v in d.variables if "mor" in v or "_sb" in v or v.endswith("bl")])
print(f"times [s]: {t[0]:.0f} to {t[-1]:.0f} ({len(t)} maps); morphological time at the end = MorFac x (t - MorStt) = "
      f"{MORFAC * (t[-1] - 86400.0) / 86400.0 / 365.25:.2f} yr")
print("     x [km]   bed start [m]   bed end [m]   change [m]")
for k in range(0, len(x), 10):
    print(f"{x[k] / 1000:10.1f} {bl[0, k]:15.4f} {bl[-1, k]:13.4f} {bl[-1, k] - bl[0, k]:12.4f}")
db = bl[-1] - bl[0]
print(f"largest rise {db.max():.4f} m at x = {x[db.argmax()] / 1000:.1f} km; largest fall {db.min():.4f} m at "
      f"x = {x[db.argmin()] / 1000:.1f} km")
