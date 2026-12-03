"""D-Flow FM 1D flow cases rerun with the second flow solver, FlowSolver = implicit1d
(the SOBEK-RE Preissmann box scheme, run by D-Flow FM in steady mode).

The cases are the flow benchmark's (../analysis-delft-benchmark/delft_cases.py, imported
read-only): normal_flow, drawdown, backwater_overbank, from case_<name>_m1.json there.
Changes from the benchmark input, each stated:
  1. FlowSolver = implicit1d in [numerics] (the point of the exercise).
  2. One cross-section location and definition per computational node, absolute levels,
     shift 0.  Needed: with implicit1d, oned_functions.f90 set_cross_sections_to_gridpoints
     maps every grid point to a cross-section location within half a cell, else -999, and
     m_initialize_flow1d_implicit.f90:308-323 stops with "There is a node without
     cross-section."  The section is the benchmark's (levels thalweg, thalweg + bank,
     thalweg + bank + EPS; widths b, b, B; main b, floodplain B - b; Manning n both); the
     thalweg is the benchmark's linear interpolation between its two locations, evaluated
     at each node.  So the geometry is the same as the benchmark's.
  3. Time: implicit1d sets the time step to DtMax (setdt.f90:157) and solves a steady state
     each step (m_initialize_flow1d_implicit.f90:190, steady = .true.).  NSTEP steps of
     DT s, map every step; steadiness is judged from the change between the last two maps.
  4. Variant "fm_pernode": the DEFAULT solver (no FlowSolver key) on the same per-node
     geometry, 30 days as the benchmark, a control that change 2 alone moves nothing.
  [implicit1d] keys are left at their defaults (m_f1dimp.f90) unless a variant says so.

Run: python sre_flow.py <variant> [<variant> ...]    (writes, runs, extracts)
     python sre_flow.py list
Writes sre_<variant>.json: x [m], water level [m] at every map time, at the last and the
previous map, discharge at nodes if written.
"""
import json, os, shutil, subprocess, sys
import numpy as np
import netCDF4

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "analysis-delft-benchmark")
sys.path.insert(0, BENCH)
import delft_cases as dc                                    # noqa: E402 (read-only use)

RUNNER = ("/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/"
          "scratchpad/bin/run_fm1dsre.sh")   # copy of ~/models/Delft3D-install/bin/dflowfm (cmp identical)
# patched copy (initialized SOFLOW locals, per-iteration log; ~/models/Delft3D-build/sre-patch, REPORT.md Q1),
# used by the variants named srep_*
RUNNER_P = ("/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/"
            "scratchpad/bin/run_fm1dsrep.sh")  # copy of ~/models/Delft3D-build/dflowfm-ninja-sre/dflowfm_cli_exe/dflowfm
# second patch (also prslot = 0 and the strhis(9,1) heap overwrite guarded; REPORT.md Q1), variants srp2_*
RUNNER_P2 = ("/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/"
             "scratchpad/bin/run_fm1dsrep2.sh")
DT = 3600.0
NSTEP = 10
VARIANTS = {}
for c in dc.CASES:
    VARIANTS[f"sre_{c}"] = dict(case=c, solver="implicit1d", DX=100.0, extra="", days=None)
    VARIANTS[f"fm_pernode_{c}"] = dict(case=c, solver=None, DX=100.0, extra="", days=30)
# [implicit1d] key sets tried (each a stated departure from the m_f1dimp.f90 defaults:
# omega 0.5, epsh 1e-5 m, epsq 1e-5 m3/s, epsqrl 1e-10, flitmx 100); name sre_<case>+<opt>
OPTS = {
    "it1000": "flitmx = 1000\n",
    "gui": "epsh = 1.0e-3\nepsq = 1.0e-1\n",          # the SRE GUI defaults quoted in m_f1dimp.f90
    "om02": "omega = 0.2\n",
    "om02it1000": "omega = 0.2\nflitmx = 1000\n",
    "epsq01it1000": "epsq = 1.0e-1\nflitmx = 1000\n",
    "dhtyp0it1000": "dhtyp = 0.0\nflitmx = 1000\n",
    "om1it1000": "omega = 1.0\nflitmx = 1000\n",
    "cfl10it1000": "cflpse = 10.0\nflitmx = 1000\n",
    "cfl100it1000": "cflpse = 100.0\nflitmx = 1000\n",
    "dhtyp0cfl10": "dhtyp = 0.0\ncflpse = 10.0\nflitmx = 1000\n",
    "dhtyp0cfl100": "dhtyp = 0.0\ncflpse = 100.0\nflitmx = 1000\n",
    "dhtyp0cfl1000": "dhtyp = 0.0\ncflpse = 1000.0\nflitmx = 1000\n",
}
for c in dc.CASES:
    for k, e in OPTS.items():
        VARIANTS[f"sre_{c}+{k}"] = dict(case=c, solver="implicit1d", DX=100.0, extra="\n[implicit1d]\n" + e, days=None)
for k in list(VARIANTS):
    if k.startswith("sre_"):
        VARIANTS["srep_" + k[4:]] = dict(VARIANTS[k], patched=True)
        VARIANTS["srp2_" + k[4:]] = dict(VARIANTS[k], patched=2)


def write_variant(name):
    v = VARIANTS[name]
    g = json.load(open(os.path.join(BENCH, f"case_{v['case']}_m1.json")))
    wd = os.path.join(HERE, f"work_{name}")
    dc.DX = v["DX"]
    tstop = v["days"] * 86400.0 if v["days"] else NSTEP * DT
    v["nstep"] = None if v["days"] else NSTEP
    dc.TSTOP = tstop
    dc.write_case(g, wd)                     # benchmark input, then the stated changes
    xbl, b, B, bank = g["x_bl"], g["b"], g["B"], g["bank"]
    zt0 = g["z_t"][0]
    zt1 = g["z_bl_floodplain"] - bank
    eps = dc.EPS
    n = int(round(xbl / dc.DX)) + 1
    xs = np.linspace(0.0, xbl, n)            # the same node positions as write_network
    defs = ["[General]\n    fileVersion = 3.00\n    fileType    = crossDef\n"]
    locs = ["[General]\n    fileVersion = 3.00\n    fileType    = crossLoc\n"]
    for k, x in enumerate(xs):
        z = zt0 + (zt1 - zt0) * x / xbl
        defs.append(f"""
[Definition]
    id          = def_{k}
    type        = zwRiver
    thalweg     = 0.0
    numLevels   = 3
    levels      = {z:.10f} {z + bank:.10f} {z + bank + eps:.10f}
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
    chainage     = {x:.4f}
    shift        = 0.0
    definitionId = def_{k}
""")
    open(os.path.join(wd, "crsdef.ini"), "w").write("".join(defs))
    open(os.path.join(wd, "crsloc.ini"), "w").write("".join(locs))
    mdu = open(os.path.join(wd, "river.mdu")).read()
    if v["solver"]:
        mdu = mdu.replace("[numerics]\n", f"[numerics]\nFlowSolver              = {v['solver']}\n")
        mdu = mdu.replace("DtUser                  = 3600.", f"DtUser                  = {DT:.1f}")
        mdu = mdu.replace("DtMax                   = 600.", f"DtMax                   = {DT:.1f}")
        mdu = mdu.replace(f"MapInterval             = {dc.MAPINT:.1f}", f"MapInterval             = {DT:.1f}")
    mdu = mdu + v["extra"]
    open(os.path.join(wd, "river.mdu"), "w").write(mdu)
    return wd


def extract(name):
    wd = os.path.join(HERE, f"work_{name}")
    ds = netCDF4.Dataset(os.path.join(wd, "output", "river_map.nc"))
    get = lambda k: ds[k][:].data if k in ds.variables else None
    s1, t = get("mesh1d_s1"), get("time")
    q1 = get("mesh1d_q1")
    out = dict(name=name, **{k: VARIANTS[name].get(k) for k in ("case", "solver", "DX", "extra", "nstep")},
               x=get("mesh1d_node_offset").tolist(), t=t.tolist(), water_all=s1.tolist(),
               water=s1[-1].tolist(), water_prev=s1[-2].tolist(),
               bl=get("mesh1d_flowelem_bl").tolist(),
               q1_last=None if q1 is None else q1[-1].tolist(),
               step_max_change=[float(np.abs(s1[i] - s1[i - 1]).max()) for i in range(1, len(t))])
    ds.close()
    f = os.path.join(wd, "FM1DIMP.dia")      # SRE's own message file (implicit1d runs only)
    out["sre_noconv_steps"] = open(f).read().count("No convergence") if os.path.exists(f) else None
    # patched binary only: one 'ITER' line per iteration (SOCONV): per solve, the number of
    # iterations, the last largest |dh| [m] and |dQ| [m3/s] increments, and whether conv = 1 was reached
    solves = []
    if os.path.exists(f):
        for line in open(f):
            if line.startswith("ITER"):
                w = line.split()
                it, dh, dq, cv = int(w[1]), abs(float(w[3])), abs(float(w[7])), int(w[11])
                if it == 1:
                    solves.append(dict(iters=0, dh=None, dq=None, conv=0))
                solves[-1].update(iters=it, dh=dh, dq=dq, conv=cv)
    out["solves"] = solves
    json.dump(out, open(os.path.join(HERE, f"{name}.json" if name.startswith("sre") else f"sre_{name}.json"), "w"))
    return out


if __name__ == "__main__":
    names = [a for a in sys.argv[1:] if not a.startswith("nstep=")]
    for a in sys.argv[1:]:                       # nstep=<n>: number of implicit1d steps (default NSTEP)
        if a.startswith("nstep="):
            NSTEP = int(a.split("=")[1])
    if names == ["list"] or not names:
        print(__doc__)
        for k, v in VARIANTS.items():
            print(k, v)
        sys.exit(0)
    print(f"DT = {DT} s, NSTEP = {NSTEP} (implicit1d); executable {RUNNER}", flush=True)
    procs = {}
    for name in names:
        wd = write_variant(name)
        print(f"{name}: {VARIANTS[name]} written to {wd}", flush=True)
        exe = {None: RUNNER, True: RUNNER_P, 2: RUNNER_P2}[VARIANTS[name].get("patched")]
        procs[name] = subprocess.Popen([exe, "--autostartstop", "river.mdu"], cwd=wd,
                                       stdout=open(os.path.join(wd, "run.log"), "w"),
                                       stderr=subprocess.STDOUT)
    for name in names:
        rc = procs[name].wait(timeout=12 * 3600)
        print(f"{name}: dflowfm exit code {rc}", flush=True)
        try:
            o = extract(name)
        except Exception as e:                       # report, do not hide
            print(f"  extract failed: {e!r}", flush=True)
            continue
        print(f"  steps reported 'SOFLOW No convergence' in FM1DIMP.dia: {o['sre_noconv_steps']}", flush=True)
        if o["solves"]:
            print("  per solve (patched log): iterations / last max|dh| [m] / last max|dQ| [m3/s] / converged: "
                  + "; ".join(f"{v['iters']}/{v['dh']:.1e}/{v['dq']:.1e}/{v['conv']}" for v in o["solves"]), flush=True)
        print(f"  last map t = {o['t'][-1]:.0f} s; largest |change| per map interval [mm]: "
              + " ".join(f"{c * 1000:.4f}" for c in o["step_max_change"]), flush=True)
