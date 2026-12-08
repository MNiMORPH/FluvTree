"""D-Flow FM 1D side of the flow benchmark: writes and runs the SAME cases as the
MASCARET check (docs/analysis-mascaret-check), read from case_<name>_m1.json
(written in this directory by ../analysis-mascaret-check/ours.py).

Model (one per case, in work_<name>/):
- one straight branch from x = 0 to x_bl (base level), computational nodes every
  DX m (as MASCARET's sections);
- one tabulated cross-section definition (type zwRiver, the river variant of zw that
  takes frictionIds per section): a rectangular channel of width b and
  bank height `bank`, beside a flat floodplain to a total width B with vertical
  valley walls.  Levels (relative to the thalweg) 0, bank, bank + EPS; flow and
  total widths b, b, B; main section width b, floodplain-1 section width B - b.
  D-Flow FM sums the conveyances of the two sections (vertical split, the interface
  is not wetted perimeter): the divided-channel method.  Two cross-section
  locations (x = 0 and x = x_bl) with the thalweg as `shift`; linear interpolation
  between them, as MASCARET's two profiles.
- Manning n in both sections (roughness-Main.ini, roughness-FloodPlain1.ini).
- Upstream: constant discharge Q; downstream: constant water level level_bl.
- Initial condition: water depth = bank height everywhere (bankfull normal flow).
- Run to TSTOP; output map every MAPINT s.  Steady state is judged afterwards from
  the change of water level between the last two map times (printed).

Run: python delft_cases.py            (writes, runs, and extracts)
     python delft_cases.py write      (writes only)
Writes delft_<name>.json: x [m], water level [m] at the computational nodes at the
last map time and at the one before.
"""
import json, os, shutil, subprocess, sys
import numpy as np
import netCDF4

HERE = os.path.dirname(os.path.abspath(__file__))
DFLOWFM = os.path.expanduser("~/models/Delft3D-install/bin/run_dflowfm.sh")
DX = 100.0          # node spacing [m], as MASCARET's sections (choice, see REPORT.md)
EPS = 1.0e-3        # height over which the width steps from b to B at the bank top [m] (choice)
TSTOP = 30 * 86400.0
MAPINT = 86400.0
CASES = ("normal_flow", "drawdown", "backwater_overbank")


def write_network(path, L, dx):
    n = int(round(L / dx)) + 1
    off = np.linspace(0.0, L, n)
    ds = netCDF4.Dataset(path, "w", format="NETCDF4")
    ds.Conventions = "CF-1.8 UGRID-1.0 Deltares-0.10"
    for d, v in (("network_nEdges", 1), ("network_nNodes", 2), ("network_nGeometryNodes", 2),
                 ("strLengthIds", 40), ("strLengthLongNames", 80), ("Two", 2),
                 ("mesh1d_nNodes", n), ("mesh1d_nEdges", n - 1)):
        ds.createDimension(d, v)

    def var(name, typ, dims, data=None, **att):
        v = ds.createVariable(name, typ, dims)
        for k, a in att.items():
            setattr(v, k, a)
        if data is not None:
            v[:] = data
        return v

    def chars(name, dims, strings, width, **att):
        v = ds.createVariable(name, "S1", dims)
        for k, a in att.items():
            setattr(v, k, a)
        v[:] = netCDF4.stringtochar(np.array([s.ljust(width) for s in strings], dtype="S%d" % width))

    var("network", "i4", (), cf_role="mesh_topology", long_name="Topology data of 1D network",
        edge_dimension="network_nEdges", edge_geometry="network_geometry",
        edge_node_connectivity="network_edge_nodes", node_coordinates="network_node_x network_node_y",
        node_dimension="network_nNodes", topology_dimension=1, node_id="network_node_id",
        node_long_name="network_node_long_name", branch_id="network_branch_id",
        branch_long_name="network_branch_long_name", edge_length="network_edge_length")
    var("network_edge_nodes", "i4", ("network_nEdges", "Two"), [[0, 1]], cf_role="edge_node_connectivity",
        start_index=0)
    chars("network_branch_id", ("network_nEdges", "strLengthIds"), ["river"], 40)
    chars("network_branch_long_name", ("network_nEdges", "strLengthLongNames"), [""], 80)
    var("network_edge_length", "f8", ("network_nEdges",), [L], units="m")
    chars("network_node_id", ("network_nNodes", "strLengthIds"), ["up", "down"], 40)
    chars("network_node_long_name", ("network_nNodes", "strLengthLongNames"), ["", ""], 80)
    var("network_node_x", "f8", ("network_nNodes",), [0.0, L], units="m", standard_name="projection_x_coordinate")
    var("network_node_y", "f8", ("network_nNodes",), [0.0, 0.0], units="m", standard_name="projection_y_coordinate")
    var("network_geometry", "i4", (), geometry_type="line", node_count="network_geom_node_count",
        node_coordinates="network_geom_x network_geom_y")
    var("network_geom_node_count", "i4", ("network_nEdges",), [2])
    var("network_geom_x", "f8", ("network_nGeometryNodes",), [0.0, L], units="m",
        standard_name="projection_x_coordinate")
    var("network_geom_y", "f8", ("network_nGeometryNodes",), [0.0, 0.0], units="m",
        standard_name="projection_y_coordinate")
    var("network_branch_order", "i4", ("network_nEdges",), [-1], mesh="network", location="edge")
    var("network_branch_type", "i4", ("network_nEdges",), [1], mesh="network", location="edge")
    var("mesh1d", "i4", (), cf_role="mesh_topology", long_name="Topology data of 1D mesh",
        topology_dimension=1, coordinate_space="network", edge_node_connectivity="mesh1d_edge_nodes",
        node_dimension="mesh1d_nNodes", edge_dimension="mesh1d_nEdges",
        node_coordinates="mesh1d_node_branch mesh1d_node_offset mesh1d_node_x mesh1d_node_y",
        edge_coordinates="mesh1d_edge_branch mesh1d_edge_offset mesh1d_edge_x mesh1d_edge_y",
        node_id="mesh1d_node_id", node_long_name="mesh1d_node_long_name")
    var("mesh1d_node_branch", "i4", ("mesh1d_nNodes",), np.zeros(n, int), start_index=0)
    var("mesh1d_node_offset", "f8", ("mesh1d_nNodes",), off, units="m")
    var("mesh1d_node_x", "f8", ("mesh1d_nNodes",), off, units="m", standard_name="projection_x_coordinate")
    var("mesh1d_node_y", "f8", ("mesh1d_nNodes",), np.zeros(n), units="m",
        standard_name="projection_y_coordinate")
    em = 0.5 * (off[1:] + off[:-1])
    var("mesh1d_edge_branch", "i4", ("mesh1d_nEdges",), np.zeros(n - 1, int), start_index=0)
    var("mesh1d_edge_offset", "f8", ("mesh1d_nEdges",), em, units="m")
    var("mesh1d_edge_x", "f8", ("mesh1d_nEdges",), em, units="m", standard_name="projection_x_coordinate")
    var("mesh1d_edge_y", "f8", ("mesh1d_nEdges",), np.zeros(n - 1), units="m",
        standard_name="projection_y_coordinate")
    chars("mesh1d_node_id", ("mesh1d_nNodes", "strLengthIds"), ["river_%.3f" % o for o in off], 40)
    chars("mesh1d_node_long_name", ("mesh1d_nNodes", "strLengthLongNames"), [""] * n, 80)
    var("mesh1d_edge_nodes", "i4", ("mesh1d_nEdges", "Two"), np.c_[np.arange(n - 1), np.arange(1, n)],
        cf_role="edge_node_connectivity", start_index=0)
    ds.close()
    return off


def write_case(g, wd):
    shutil.rmtree(wd, ignore_errors=True)
    os.makedirs(wd)
    xbl, b, B, bank, Q, n_man = g["x_bl"], g["b"], g["B"], g["bank"], g["Q"], g["manning_n"]
    zt0 = g["z_t"][0]                                  # thalweg at x = 0
    zt1 = g["z_bl_floodplain"] - bank                  # thalweg at base level (as MASCARET)
    write_network(os.path.join(wd, "river_net.nc"), xbl, DX)
    w = lambda name, text: open(os.path.join(wd, name), "w").write(text)
    w("crsdef.ini", f"""[General]
    fileVersion = 3.00
    fileType    = crossDef

[Definition]
    id          = compound
    type        = zwRiver
    thalweg     = 0.0
    numLevels   = 3
    levels      = 0.0 {bank:.10f} {bank + EPS:.10f}
    flowWidths  = {b:.10f} {b:.10f} {B:.10f}
    totalWidths = {b:.10f} {b:.10f} {B:.10f}
    mainWidth   = {b:.10f}
    fp1Width    = {B - b:.10f}
    fp2Width    = 0.0
    frictionIds = Main;FloodPlain1
""")
    w("crsloc.ini", f"""[General]
    fileVersion = 3.00
    fileType    = crossLoc

[CrossSection]
    id           = cs_up
    branchId     = river
    chainage     = 0.0
    shift        = {zt0:.10f}
    definitionId = compound

[CrossSection]
    id           = cs_down
    branchId     = river
    chainage     = {xbl:.4f}
    shift        = {zt1:.10f}
    definitionId = compound
""")
    for sec in ("Main", "FloodPlain1"):
        w(f"roughness-{sec}.ini", f"""[General]
    fileVersion = 3.01
    fileType    = roughness

[Global]
    frictionId    = {sec}
    frictionType  = Manning
    frictionValue = {n_man:.10f}
""")
    w("boundaries.bc", f"""[forcing]
    name              = up
    function          = timeseries
    timeInterpolation = linear
    quantity          = time
    unit              = seconds since 2000-01-01 00:00:00
    quantity          = dischargebnd
    unit              = m3/s
0.0 {Q:.6f}
{TSTOP * 2:.1f} {Q:.6f}

[forcing]
    name              = down
    function          = timeseries
    timeInterpolation = linear
    quantity          = time
    unit              = seconds since 2000-01-01 00:00:00
    quantity          = waterlevelbnd
    unit              = m
0.0 {g['level_bl']:.10f}
{TSTOP * 2:.1f} {g['level_bl']:.10f}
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
    value    = {bank:.10f}
""")
    w("river.mdu", f"""[model]
Program                 = D-Flow FM
MDUFormatVersion        = 1.09
AutoStart               = 0

[geometry]
NetFile                 = river_net.nc
CrossDefFile            = crsdef.ini
CrossLocFile            = crsloc.ini
FrictFile               = roughness-Main.ini;roughness-FloodPlain1.ini
IniFieldFile            = initialFields.ini
BedlevType              = 1
Conveyance2D            = -1

[numerics]
CFLMax                  = 0.7

[physics]
UnifFrictCoef           = {n_man:.10f}
UnifFrictType           = 1
UnifFrictCoef1D         = {n_man:.10f}
Ag                      = 9.805

[time]
RefDate                 = 20000101
Tunit                   = S
DtUser                  = 3600.
DtMax                   = 600.
DtInit                  = 10.
TStart                  = 0.
TStop                   = {TSTOP:.1f}

[external forcing]
ExtForceFileNew         = bnd.ext

[output]
OutputDir               = output
HisInterval             = 0.
MapInterval             = {MAPINT:.1f}
RstInterval             = 0.
MapFormat               = 4
""")


def run_case(wd):
    with open(os.path.join(wd, "run.log"), "w") as log:
        r = subprocess.run([DFLOWFM, "--autostartstop", "river.mdu"], cwd=wd, stdout=log,
                           stderr=subprocess.STDOUT, timeout=7200)
    return r.returncode


def extract(name, wd):
    ds = netCDF4.Dataset(os.path.join(wd, "output", "river_map.nc"))
    x = ds["mesh1d_node_offset"][:].data
    s1 = ds["mesh1d_s1"][:].data
    t = ds["time"][:].data
    bl = ds["mesh1d_flowelem_bl"][:].data if "mesh1d_flowelem_bl" in ds.variables else None
    ds.close()
    out = dict(name=name, x=x.tolist(), water=s1[-1].tolist(), water_prev=s1[-2].tolist(),
               t=float(t[-1]), t_prev=float(t[-2]), DX=DX, EPS=EPS,
               bed=None if bl is None else bl.tolist())
    json.dump(out, open(os.path.join(HERE, f"delft_{name}.json"), "w"))
    return out


if __name__ == "__main__":
    print(__doc__)
    print(f"DX = {DX} m (node spacing), EPS = {EPS} m (bank-top width step), TSTOP = {TSTOP} s, "
          f"map every {MAPINT} s; executable {DFLOWFM}")
    write_only = "write" in sys.argv[1:]
    for name in CASES:
        g = json.load(open(os.path.join(HERE, f"case_{name}_m1.json")))
        wd = os.path.join(HERE, f"work_delft_{name}")
        write_case(g, wd)
        print(f"{name}: written to {wd}")
    if write_only:
        sys.exit(0)
    procs = {}
    for name in CASES:                      # the three runs in parallel, one process each
        wd = os.path.join(HERE, f"work_delft_{name}")
        procs[name] = subprocess.Popen([DFLOWFM, "--autostartstop", "river.mdu"], cwd=wd,
                                       stdout=open(os.path.join(wd, "run.log"), "w"), stderr=subprocess.STDOUT)
    for name in CASES:
        wd = os.path.join(HERE, f"work_delft_{name}")
        rc = procs[name].wait(timeout=4 * 3600)
        print(f"{name}: dflowfm exit code {rc}; log {wd}/run.log")
        if rc != 0:
            continue
        o = extract(name, wd)
        d = np.abs(np.array(o["water"]) - np.array(o["water_prev"]))
        print(f"  water level at the last map time t = {o['t']:.0f} s; largest |change| since "
              f"t = {o['t_prev']:.0f} s: {d.max() * 1000:.4f} mm (at x = {o['x'][int(d.argmax())]:.0f} m)")
