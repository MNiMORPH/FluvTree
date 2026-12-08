"""Bed-change cases (../analysis-bedchange-benchmark: case0 equilibrium, caseA base level +3 m,
caseB supply doubled) rerun with D-Flow FM's morphology on top of FlowSolver = implicit1d.

The input is written by the benchmark's own delft_bedchange.write (imported read-only; its
module variable HERE is pointed at THIS directory so nothing is written there), then changed
in these stated respects only:
  1. [numerics] FlowSolver = implicit1d, and an [implicit1d] block (IMP below: fixed pseudo
     time step, dhtyp 0, cflpse 10, the setting that wandered least in the flow cases,
     REPORT.md Q1-Q2; flitmx as given).
  2. Time: implicit1d takes dt = DtMax and solves a steady flow each step (setdt.f90:157,
     m_initialize_flow1d_implicit.f90:190), so the hydrodynamic spin-up of the benchmark is
     not needed: MorStt = SPIN_STEPS x DT.  MorFac = 1 by default and DT = DtUser = DtMax =
     YR / STEPS_PER_YR, so the bed advances DT per step (an explicit Exner step, as in the
     default solver).  Map output every model year.
  Everything else (section, transport law, ACal, boundaries, Idensform, ISlope, MorCFL) is the
  benchmark's.  Runs use the second patched binary (SOFLOW locals initialized, heap overwrite guarded;
  REPORT.md Q1) unless
  unpatched=1.
Run: python sre_bedchange.py <case> [dx=200] [years=50] [spy=400] [morfac=1] [flitmx=100] [tag=<t>] [unpatched=1] [write|extract]
Writes work_bed_<case>_dx<DX>_spy<spy>[_tag]/ and bed_<case>_dx<DX>_spy<spy>[_tag].json in the
benchmark's JSON layout (x, times_yr, bed, water, ...) so its comparison method applies.
"""
import json, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BCB = os.path.join(HERE, "..", "analysis-bedchange-benchmark")
sys.path.insert(0, BCB)
import delft_bedchange as dbc                               # noqa: E402 (read-only use)

SCR = "/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/bin/"
SPIN_STEPS = 2


def main():
    a = sys.argv[1:]
    case = a[0]
    kw = dict(s.split("=") for s in a[1:] if "=" in s)
    dx, years = float(kw.get("dx", 200)), float(kw.get("years", 50))
    spy, morfac, flitmx = int(kw.get("spy", 400)), float(kw.get("morfac", 1)), int(kw.get("flitmx", 100))
    tag = ("_" + kw["tag"]) if "tag" in kw else ""
    # second patch (REPORT.md Q1): the first patch's binary aborted after about 1.6 model years with heap
    # corruption ("malloc(): unaligned tcache chunk"), from SOFLOW's strhis(9,1) write with no structures
    runner = SCR + ("run_fm1dsre.sh" if kw.get("unpatched") == "1" else "run_fm1dsrep2.sh")
    name = f"bed_{case}_dx{int(dx)}_spy{spy}{tag}"
    wd = os.path.join(HERE, "work_" + name)
    YR = dbc.YR
    DT = YR / spy / morfac                        # hydrodynamic step; bed step = DT x MorFac
    dbc.HERE = HERE                               # write into this directory, not the benchmark's
    dbc.SPIN = SPIN_STEPS * DT
    dbc.DTUSER = DT
    dbc.TAG = "_sretmp_" + name                   # unique temporary name (runs go in parallel)
    p = dict(level=dbc.H_N + (dbc.RISE if case == "caseA" else 0.0),
             supply=dbc.QS_EQ * (2.0 if case == "caseB" else 1.0), tstop=dbc.SPIN + years * YR / morfac)
    imp = f"\n[implicit1d]\ndhtyp = 0.0\ncflpse = 10.0\nflitmx = {flitmx}\n"
    print(__doc__)
    print(f"case {case}, dx {dx}, years {years}, steps per yr {spy}, MorFac {morfac}, DT {DT} s, "
          f"MorStt {dbc.SPIN} s, flitmx {flitmx}, runner {runner}", flush=True)
    if "extract" not in a:
        tmp_wd, p = dbc.write(case, morfac, dx, years)
        if os.path.exists(wd):
            import shutil
            shutil.rmtree(wd)
        os.rename(tmp_wd, wd)
        mdu = open(os.path.join(wd, "river.mdu")).read()
        mdu = mdu.replace("[numerics]\n", "[numerics]\nFlowSolver              = implicit1d\n")
        mdu = mdu.replace("DtMax                   = 600.", f"DtMax                   = {DT:.6f}")
        mdu = mdu.replace("DtInit                  = 10.", f"DtInit                  = {DT:.6f}")
        if DT > 86400.0:   # D-Flow FM refuses updateRoughnessInterval (default 86400 s) < DtUser; roughness is constant here
            mdu = mdu.replace("[time]\n", f"[time]\nupdateRoughnessInterval = {DT:.6f}\n")
        open(os.path.join(wd, "river.mdu"), "w").write(mdu + imp)
        print("written", wd, p, flush=True)
        if "write" in a:
            return
        r = subprocess.run([runner, "--autostartstop", "river.mdu"], cwd=wd,
                           stdout=open(os.path.join(wd, "run.log"), "w"), stderr=subprocess.STDOUT)
        print("dflowfm exit code", r.returncode, flush=True)
    dbc.TAG = tag
    o = dbc.extract(case, morfac, dx, wd, p)      # writes delft_<case>_mf.._dx..<tag>.json into HERE
    src = os.path.join(HERE, f"delft_{case}_mf{int(morfac)}_dx{int(dx)}{tag}.json")
    o.update(name=name, steps_per_yr=spy, flitmx=flitmx, solver="implicit1d")
    f = os.path.join(wd, "FM1DIMP.dia")
    its = [int(l.split()[1]) for l in open(f) if l.startswith("ITER")] if os.path.exists(f) else []
    starts = [i for i, v in enumerate(its) if v == 1]
    o["solves"] = len(starts)
    o["solves_at_flitmx"] = int(sum(1 for k, s in enumerate(starts)
                                    if (starts[k + 1] if k + 1 < len(starts) else len(its)) - s >= flitmx))
    json.dump(o, open(os.path.join(HERE, name + ".json"), "w"))
    os.remove(src)
    print("extracted", wd, len(o["times_yr"]), "maps; times (yr):", [round(v, 3) for v in o["times_yr"]],
          f"; solves {o['solves']}, of which at flitmx {o['solves_at_flitmx']}", flush=True)
    b = np.array(o["bed"])
    print("bed change since first map, max / min [m]:", float((b[-1] - b[0]).max()), float((b[-1] - b[0]).min()))


if __name__ == "__main__":
    main()
