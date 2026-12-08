"""D-Flow FM 1D side of the bed-change benchmark: fixed width, no floodplain.

One straight branch from x = 0 to x_bl = 202 km, nodes every DX.  At every node its
own cross-section definition (D-Flow FM requires this for morphological updating):
type zwRiver, two levels, the initial bed and TOP above it, width B_CH at both, main
section width B_CH, no floodplain (vertical walls to TOP, and above it the table is
extended at the same width).  The levels are absolute and the shift 0, because the 1D
bed update (m_fm_update_crosssections.f90) sets the bed to the table's lowest level and
ignores the shift (its own TODO); with a shift it set the bed to 0 everywhere in a trial.  Manning n on the main section.  Initial bed z =
S0 (x_bl - x), z = 0 at x_bl.
Flow: upstream discharge Q; downstream water level (case0 and caseB: normal depth
h_n of the initial slope above z = 0; caseA: h_n + RISE), held from t = 0.
Sediment: one bed-load fraction, D50 0.5 mm, RhoSol 2650, CDryB = (1 - 0.35) 2650
(porosity 0.35), Engelund-Hansen (TraFrm 1, ACal = ACAL, SusFac 0), bed-slope effect off
(ISlope 1), IniSedThick 100 m.  Upstream bed boundary: IBedCond 5, transport excl.
pores per unit width = supply / B_CH from a .bcm table (case0, caseA: Q_s,eq; caseB:
2 Q_s,eq); water density uniform at Rhomean = 1000 (Idensform = 0; the default, UNESCO with
background salinity 30 psu and 20 deg C, put the transport 6.1 % above FluvTree's); downstream: the default (IBedCond 1, which D-Flow FM turns into a free bed
where the transport leaves the domain, m_fm_bott3d.f90).
Time: hydrodynamic spin-up SPIN (MorStt, in Tunit = seconds as D-Flow FM reads it) without
bed change, then MorFac; map output every model year of morphological time.  MorCFL = 0:
the default morphological time-step limit (fm_mor_maxtimestep.f90) divides by the flow
cell area ba, which for 1D nodes is dx times Uniformwidth1D (2 m), not dx times the
channel width, and cut the step to 0.0126 s in a trial (see REPORT.md).
Run: python delft_bedchange.py <case> morfac=<M> dx=<DX> [years=<T>] [spin_days=<d>] [tag=<t>] [izbndpos=0|1] [write | extract]
Writes work_<case>_mf<M>_dx<DX>/ and, after the run, delft_<case>_mf<M>_dx<DX>.json.
"""
import json, os, subprocess, sys
import numpy as np
import netCDF4

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-delft-benchmark"))
from delft_cases import write_network          # the same network writer as the flow cases

EXE = os.path.expanduser("~/models/Delft3D-install/bin/run_dflowfm.sh")
YR = 365.25 * 86400.0
B_CH = 2419.839098914469
Q, N_MAN, S0, X_BL, D50 = 12000.0, 0.035, 1.5e-4, 202e3, 0.5e-3
RHOSOL, LAMBDA_P, G = 2650.0, 0.35, 9.805
RISE, TOP = 3.0, 50.0                           # proposals (see REPORT.md)
DTUSER = YR / 10000.0                           # forcing/output interval; divides the map interval
SPIN = round(30 * 86400.0 / DTUSER) * DTUSER    # about 30 days, a multiple of DTUSER (proposal)
TAG = ""
IZBNDPOS = 0                                    # D-Flow FM default (water-level boundary position)
# normal depth and equilibrium load of the initial slope, from FluvTree's closure
# (verify_formulas.py shows the two transport laws agree to rounding)
H_N = 4.915351832199288
# D-Flow FM's transport at its own node depth and velocity, uniform flow, came out 0.992242 times the
# Engelund-Hansen formula with ACal = 1 and Idensform = 0 (REPORT.md section 6); this compensates it
ACAL = 1.007819
QS_EQ = 0.574913821103347


def write(case, morfac, dx, years):
    global SPIN
    wd = os.path.join(HERE, f"work_{case}_mf{int(morfac)}_dx{int(dx)}{TAG}")
    os.makedirs(os.path.join(wd), exist_ok=True)
    w = lambda name, text: open(os.path.join(wd, name), "w").write(text)
    xs = write_network(os.path.join(wd, "river_net.nc"), X_BL, dx)
    defs = ["[General]\n    fileVersion = 3.00\n    fileType    = crossDef\n"]
    locs = ["[General]\n    fileVersion = 3.00\n    fileType    = crossLoc\n"]
    for k, x in enumerate(xs):
        defs.append(f"""
[Definition]
    id          = def_{k}
    type        = zwRiver
    thalweg     = 0.0
    numLevels   = 2
    levels      = {S0 * (X_BL - x):.10f} {S0 * (X_BL - x) + TOP:.10f}
    flowWidths  = {B_CH:.10f} {B_CH:.10f}
    totalWidths = {B_CH:.10f} {B_CH:.10f}
    mainWidth   = {B_CH:.10f}
    fp1Width    = 0.0
    fp2Width    = 0.0
    frictionIds = Main
""")
        locs.append(f"""
[CrossSection]
    id           = cs_{k}
    branchId     = river
    chainage     = {x:.4f}
    shift        = 0.0
    definitionId = def_{k}
""")
    w("crsdef.ini", "".join(defs)); w("crsloc.ini", "".join(locs))
    w("roughness-Main.ini", f"""[General]
    fileVersion = 3.01
    fileType    = roughness

[Global]
    frictionId    = Main
    frictionType  = Manning
    frictionValue = {N_MAN:.10f}
""")
    level = H_N + (RISE if case == "caseA" else 0.0)
    supply = QS_EQ * (2.0 if case == "caseB" else 1.0)
    tstop = SPIN + years * YR / morfac
    w("boundaries.bc", f"""[forcing]
    name              = up
    function          = timeseries
    timeInterpolation = linear
    quantity          = time
    unit              = seconds since 2000-01-01 00:00:00
    quantity          = dischargebnd
    unit              = m3/s
0.0 {Q:.6f}
{tstop * 2:.1f} {Q:.6f}

[forcing]
    name              = down
    function          = timeseries
    timeInterpolation = linear
    quantity          = time
    unit              = seconds since 2000-01-01 00:00:00
    quantity          = waterlevelbnd
    unit              = m
0.0 {level:.10f}
{tstop * 2:.1f} {level:.10f}
""")
    w("bnd.ext", """[General]
    fileVersion = 2.01
    fileType    = extForce

[Boundary]
    quantity    = dischargebnd
    nodeId      = up
    forcingFile = boundaries.bc

[Boundary]
    quantity    = waterlevelbnd
    nodeId      = down
    forcingFile = boundaries.bc
""")
    w("initialFields.ini", """[General]
    fileVersion = 2.00
    fileType    = iniField

[Initial]
    quantity     = waterdepth
    dataFile     = InitialWaterDepth.ini
    dataFileType = 1dField
""")
    w("InitialWaterDepth.ini", f"""[General]
    fileVersion = 2.00
    fileType    = 1dField

[Global]
    quantity = waterdepth
    unit     = m
    value    = {H_N:.10f}
""")
    w("sand.sed", f"""[SedimentFileInformation]
   FileVersion      = 02.00
[SedimentOverall]
   Cref             = 1.6e3
[Sediment]
   Name             = sand
   SedTyp           = bedload
   RhoSol           = {RHOSOL:.4f}
   SedDia           = {D50:.6e}
   CDryB            = {(1 - LAMBDA_P) * RHOSOL:.6f}
   IniSedThick      = 100.
   TraFrm           = 1
   ACal             = {ACAL:.6f}
   SusFac           = 0.0
""")
    w("river.mor", f"""[MorphologyFileInformation]
   FileVersion      = 02.00
[Morphology]
   MorFac           = {morfac:.4f}
   MorStt           = {SPIN:.4f}
   BedUpd           = true
   MorUpd           = true
   ISlope           = 1
   BcFil            = river.bcm
[Boundary]
   Name             = up
   IBedCond         = 5
""")
    t_end_min = tstop * 2 / 60.0
    w("river.bcm", f"""table-name           'Boundary Section : 1'
contents             'Uniform             '
location             'up                  '
time-function        'non-equidistant'
reference-time       20000101
time-unit            'minutes'
interpolation        'linear'
parameter            'time                '                     unit '[min]'
parameter            'transport excl pores sand'                unit '[m3/s/m]'
records-in-table     2
 0.0000000e+000  {supply / B_CH:.10e}
 {t_end_min:.7e}  {supply / B_CH:.10e}
""")
    w("river.mdu", f"""[model]
Program                 = D-Flow FM
MDUFormatVersion        = 1.09
AutoStart               = 0

[geometry]
NetFile                 = river_net.nc
CrossDefFile            = crsdef.ini
CrossLocFile            = crsloc.ini
FrictFile               = roughness-Main.ini
IniFieldFile            = initialFields.ini
BedlevType              = 1
Conveyance2D            = -1

[numerics]
CFLMax                  = 0.7
Izbndpos                = {IZBNDPOS}

[physics]
UnifFrictCoef           = {N_MAN:.10f}
UnifFrictType           = 1
UnifFrictCoef1D         = {N_MAN:.10f}
Ag                      = {G}
Rhomean                 = 1000.
Idensform               = 0

[sediment]
Sedimentmodelnr         = 4
SedFile                 = sand.sed
MorFile                 = river.mor
MorCFL                  = 0

[time]
RefDate                 = 20000101
Tunit                   = S
DtUser                  = {DTUSER:.6f}
DtMax                   = 600.
DtInit                  = 10.
TStart                  = 0.
TStop                   = {tstop:.4f}

[external forcing]
ExtForceFileNew         = bnd.ext

[output]
OutputDir               = output
HisInterval             = 0.
MapInterval             = {YR / morfac:.4f} {SPIN:.4f} {tstop:.4f}
RstInterval             = 0.
MapFormat               = 4
""")
    return wd, dict(level=level, supply=supply, tstop=tstop)


def extract(case, morfac, dx, wd, p):
    d = netCDF4.Dataset(os.path.join(wd, "output", "river_map.nc"))
    x = d["mesh1d_node_offset"][:].data
    t = d["time"][:].data
    bl = d["mesh1d_mor_bl"][:].data
    s1 = d["mesh1d_s1"][:].data
    tmor = (t - SPIN) * morfac / YR                    # morphological time [yr]
    sb = d["mesh1d_sbn"][:].data if "mesh1d_sbn" in d.variables else None
    d.close()
    out = dict(case=case, morfac=morfac, dx=dx, x=x.tolist(), times_yr=tmor.tolist(),
               bed=bl.tolist(), water=s1.tolist(), b=B_CH, lambda_p=LAMBDA_P, **p,
               year_s=YR, sb_out=None if sb is None else sb[:, 0, -1].tolist(),
               sbn_last=None if sb is None else sb[-1, 0].tolist())
    json.dump(out, open(os.path.join(HERE, f"delft_{case}_mf{int(morfac)}_dx{int(dx)}{TAG}.json"), "w"))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    case = a[0]
    kw = dict(s.split("=") for s in a[1:] if "=" in s)
    morfac, dx, years = float(kw.get("morfac", 1000)), float(kw.get("dx", 100)), float(kw.get("years", 200))
    TAG = "_" + kw["tag"] if "tag" in kw else ""   # distinguishes runs of different length
    IZBNDPOS = int(kw.get("izbndpos", 0))          # 0 = D-Flow FM default
    if "spin_days" in kw:                          # for short trial runs only
        SPIN = round(float(kw["spin_days"]) * 86400.0 / DTUSER) * DTUSER
    print(__doc__)
    print(f"case {case}, MorFac {morfac}, DX {dx} m, {years} yr; B_CH {B_CH}, RISE {RISE}, TOP {TOP}, "
          f"SPIN {SPIN} s, year {YR} s, H_N {H_N}, QS_EQ {QS_EQ}")
    if "extract" in a:                             # reread a finished run
        wd = os.path.join(HERE, f"work_{case}_mf{int(morfac)}_dx{int(dx)}{TAG}")
        level = H_N + (RISE if case == "caseA" else 0.0)
        supply = QS_EQ * (2.0 if case == "caseB" else 1.0)
        o = extract(case, morfac, dx, wd, dict(level=level, supply=supply, tstop=SPIN + years * YR / morfac))
        print("extracted", wd, len(o["times_yr"]), "maps")
        sys.exit(0)
    wd, p = write(case, morfac, dx, years)
    print("written", wd, p)
    if "write" in a:
        sys.exit(0)
    r = subprocess.run([EXE, "--autostartstop", "river.mdu"], cwd=wd,
                       stdout=open(os.path.join(wd, "run.log"), "w"), stderr=subprocess.STDOUT)
    print("dflowfm exit code", r.returncode)
    o = extract(case, morfac, dx, wd, p)
    print("map times (morphological yr):", [round(v, 3) for v in o["times_yr"][:3]], "...",
          [round(v, 3) for v in o["times_yr"][-2:]])
