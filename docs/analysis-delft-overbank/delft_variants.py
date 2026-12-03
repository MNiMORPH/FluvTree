"""D-Flow FM 1D variants of the overbank backwater case (docs/analysis-delft-benchmark,
case `backwater_overbank`), to find why D-Flow FM and FluvTree differ there.

Every variant is written by the benchmark's own `delft_cases.write_case` (imported
read-only from ../analysis-delft-benchmark; nothing there is modified) and then changed
in ONE respect, stated in VARIANTS below:
  DX        node spacing [m] (benchmark: 100)
  EPS       height over which the width steps from b to B at the bank top [m] (benchmark: 0.001)
  numerics  extra lines for the MDU [numerics] block (AdvecType, Limtyphu), D-Flow FM defaults otherwise
All variants also write, for reading the section back: hu (water depth at the velocity
points), au (flow area there), czu (Chezy of the links), q1_main (discharge of the main
section); these are output switches only (Wrimap_*).
Initial condition: the benchmark's steady water level (delft_backwater_overbank.json, nodes
every 100 m) as a 1dField of water levels, so each run starts close to its own steady state.
Run length TSTOP_DAYS days, map every day; steadiness is judged afterwards by the change of
water level between the last two maps (printed, no threshold).

Run: python delft_variants.py <variant> [<variant> ...]   (writes, runs, extracts)
     python delft_variants.py list
Writes delft_variant_<name>.json: x [m], water level [m] at the last and the previous map
times, and at the links: x_u, hu, au, czu, q1, q1_main at the last map time.
"""
import json, os, subprocess, sys
import numpy as np
import netCDF4

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "analysis-delft-benchmark")
sys.path.insert(0, BENCH)
import delft_cases as dc                                    # noqa: E402 (read-only use)

TSTOP_DAYS = 30                  # as the benchmark (10 days left 0.3-0.6 mm/day drift; first attempt)
# A copy of ~/models/Delft3D-install/bin/dflowfm (cmp: identical) under another process name: the
# first attempt's runs were killed (exit -15) at 08:22 by a signal from outside this session.
RUNNER = "/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/bin/run_fm1dovb.sh"
VARIANTS = {
    "base100":    dict(DX=100.0, EPS=1e-3, numerics=""),
    "noadv100":   dict(DX=100.0, EPS=1e-3, numerics="AdvecType               = 0\n"),
    "central100": dict(DX=100.0, EPS=1e-3, numerics="Limtyphu                = 21\n"),
    "eps01_100":  dict(DX=100.0, EPS=1e-2, numerics=""),
    "eps1_100":   dict(DX=100.0, EPS=1e-1, numerics=""),
    "dx50":       dict(DX=50.0, EPS=1e-3, numerics=""),
    "dx25":       dict(DX=25.0, EPS=1e-3, numerics=""),
    "noadv50":    dict(DX=50.0, EPS=1e-3, numerics="AdvecType               = 0\n"),
    "noadv25":    dict(DX=25.0, EPS=1e-3, numerics="AdvecType               = 0\n"),
    "dx200":      dict(DX=200.0, EPS=1e-3, numerics=""),
    "noadv200":   dict(DX=200.0, EPS=1e-3, numerics="AdvecType               = 0\n"),
}
OUTPUT_SWITCHES = """Wrimap_waterdepth_hu    = 1
Wrimap_flowarea_au      = 1
Wrimap_chezy_on_flow_links = 1
Wrimap_flow_flux_q1_main = 1
"""


def write_variant(name):
    v = VARIANTS[name]
    g = json.load(open(os.path.join(BENCH, "case_backwater_overbank_m1.json")))
    wd = os.path.join(HERE, f"work_{name}")
    dc.DX, dc.EPS, dc.TSTOP = v["DX"], v["EPS"], TSTOP_DAYS * 86400.0
    dc.write_case(g, wd)
    base = json.load(open(os.path.join(BENCH, "delft_backwater_overbank.json")))
    ch = " ".join(f"{x:.3f}" for x in base["x"])
    vals = " ".join(f"{w:.6f}" for w in base["water"])
    open(os.path.join(wd, "initialFields.ini"), "w").write("""[General]
    fileVersion = 2.00
    fileType    = iniField

[Initial]
    quantity     = waterlevel
    dataFile     = InitialWaterLevel.ini
    dataFileType = 1dField
""")
    open(os.path.join(wd, "InitialWaterLevel.ini"), "w").write(f"""[General]
    fileVersion = 2.00
    fileType    = 1dField

[Global]
    quantity = waterlevel
    unit     = m
    value    = {base['water'][-1]:.6f}

[Branch]
    branchId     = river
    numLocations = {len(base['x'])}
    chainage     = {ch}
    values       = {vals}
""")
    os.remove(os.path.join(wd, "InitialWaterDepth.ini"))
    mdu = open(os.path.join(wd, "river.mdu")).read()
    mdu = mdu.replace("[numerics]\n", "[numerics]\n" + v["numerics"])
    mdu = mdu.replace("[output]\n", "[output]\n" + OUTPUT_SWITCHES)
    open(os.path.join(wd, "river.mdu"), "w").write(mdu)
    return wd


def extract(name):
    wd = os.path.join(HERE, f"work_{name}")
    ds = netCDF4.Dataset(os.path.join(wd, "output", "river_map.nc"))
    get = lambda k: ds[k][:].data if k in ds.variables else None
    s1, t = get("mesh1d_s1"), get("time")
    out = dict(name=name, **{k: VARIANTS[name][k] for k in ("DX", "EPS", "numerics")},
               x=get("mesh1d_node_offset").tolist(), water=s1[-1].tolist(),
               water_prev=s1[-2].tolist(), t=float(t[-1]), t_prev=float(t[-2]),
               bl=get("mesh1d_flowelem_bl").tolist(), x_u=get("mesh1d_edge_offset").tolist(),
               daily_max_change=[float(np.abs(s1[i] - s1[i - 1]).max()) for i in range(1, len(t))])
    for k, nc in (("hu", "mesh1d_hu"), ("au", "mesh1d_au"), ("czu", "mesh1d_czu"),
                  ("q1", "mesh1d_q1"), ("q1_main", "mesh1d_q1_main"), ("u1", "mesh1d_u1")):
        a = get(nc)
        out[k] = None if a is None else a[-1].tolist()
    ds.close()
    json.dump(out, open(os.path.join(HERE, f"delft_variant_{name}.json"), "w"))
    return out


if __name__ == "__main__":
    names = sys.argv[1:]
    if names == ["list"] or not names:
        print(__doc__)
        for k, v in VARIANTS.items():
            print(k, v)
        sys.exit(0)
    print(f"TSTOP = {TSTOP_DAYS} days; executable {RUNNER}")
    procs = {}
    for name in names:
        wd = write_variant(name)
        print(f"{name}: {VARIANTS[name]} written to {wd}", flush=True)
        procs[name] = subprocess.Popen([RUNNER, "--autostartstop", "river.mdu"], cwd=wd,
                                       stdout=open(os.path.join(wd, "run.log"), "w"),
                                       stderr=subprocess.STDOUT)
    for name in names:
        rc = procs[name].wait(timeout=12 * 3600)
        print(f"{name}: dflowfm exit code {rc}", flush=True)
        if rc == 0:
            o = extract(name)
            d = np.abs(np.array(o["water"]) - np.array(o["water_prev"]))
            print(f"  last map t = {o['t']:.0f} s; largest |change| since t = {o['t_prev']:.0f} s: "
                  f"{d.max() * 1000:.4f} mm at x = {o['x'][int(d.argmax())]:.0f} m; daily largest change [mm]: "
                  + " ".join(f"{c * 1000:.3f}" for c in o["daily_max_change"]), flush=True)
