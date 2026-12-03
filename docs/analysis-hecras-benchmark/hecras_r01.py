"""Write a HEC-RAS steady-flow run file (.r01) for one river reach, without the
Windows GUI, and run the Linux steady engine (RasSteady, HEC-RAS 6.6) on it.

The .r01 is the text file that the GUI writes before a steady compute and that
RasSteady reads.  Its layout was read from the GUI-written examples shipped with
HEC-RAS 7.0.2 (EX1, MIXED, ConSpan, WAILUPE); see REPORT.md, section 5.  Fields
whose meaning is not known are copied from those examples and marked "as GUI".
The file is in US customary units (ft, cfs) whatever the project's units: the
engine converts only its output (line 8, field 4).

Two things are needed to run: the .r01 and an HDF5 file <base>.p01.tmp.hdf that
holds an empty group /Geometry (the engine writes its results into it).

Self-test: `python hecras_r01.py selftest <MIXED.r01>` parses the GUI's MIXED.r01,
writes it again with this module and reports whether the two are byte-identical.
"""
import os
import subprocess
import sys

import numpy as np

FT = 0.3048                         # m per ft (exact)
CFS = FT ** 3                       # m3/s per cfs
RAS = os.path.expanduser("~/models/HEC-RAS/Linux_RAS_v66")
HDF_WS = "Results/Steady/Output/Output Blocks/Base Output/Steady Profiles/Cross Sections/Water Surface"


def f8(v):
    """A number in an 8-character right-justified field, as the GUI writes it:
    integers without a point, no leading zero before the point, as many digits
    as fit."""
    if v is None:
        return " " * 8
    if isinstance(v, str):
        return v.rjust(8)
    if float(v) == int(v) and abs(v) < 1e7:
        s = str(int(v))
    else:
        s = None
        for d in range(7, -1, -1):
            t = f"{v:.{d}f}".rstrip("0").rstrip(".")
            t = t.replace("0.", ".", 1) if t.startswith("0.") else t.replace("-0.", "-.", 1)
            if len(t) <= 8:
                s = t
                break
    if s is None or len(s) > 8:
        raise ValueError(f"{v} does not fit in 8 columns")
    return s.rjust(8)


def L(*fields):
    return "".join(f8(x) for x in fields)


def tf(b):
    return "T" if b else "F"


def write_r01(path, *, title, reach, nodes, profiles, regime="subcritical", ws_tol=0.01,
              crit_every_xs=False, contraction=0.1, expansion=0.3, observed=None,
              si_output=False, plan_line_first="0", up_bcs=None):
    """nodes: list from upstream to downstream of dicts with keys
         rs (str, <= 8 chars), lengths (LOB, CH, ROB) to the next section downstream
         (None to leave blank), xy (list of (station, elevation)), n (list of
         (station, n)), banks (left, right), plot (x, y) schematic position.
       profiles: list of dicts: name (<= 12 chars), Q (cfs, at the first node),
         dn (downstream boundary: ("ws", elevation_ft) or ("normal", slope)),
         up (upstream boundary, same form, or None).
       All lengths and elevations in feet."""
    np_ = len(profiles)
    nn = len(nodes)
    npts = sum(len(nd["xy"]) for nd in nodes)
    nobs = 0 if observed is None else len(observed)
    sup = regime == "mixed"
    o = []
    o.append("HEC-RAS 5.0.0 Beta August 2015")                     # as GUI (all four examples)
    o.append("Section - Arrays Sizes")
    o.append(title.ljust(64))
    o.append(L(1, 1, 0, 3 * nn, npts, "F"))                         # nreach, as GUI, njunction, 3 x nodes (EX1, MIXED, WAILUPE), points
    o.append(L(np_, 1, 0, 0))                                       # nprofiles, flow-change locations
    o.append(L(nn, nn, 0, 0, 0, 0, 0, 0))                           # nodes, cross-sections
    o.append(L(0, 0, nobs, "F", "F", 0, 0, 0, 0, 0, 0, 0))
    o.append(L(0, 0, "F", tf(si_output), 0, 0, 0, "F", 0, 0, "F"))  # field 4: output in SI
    o.append(L(0))
    o.append(L(0, 0))
    o.append(L(1, 1, 0, "F", "T", tf(sup), 0, nn, 30, "F", "F", "F", 0))
    o.append(L(np_))
    o.append(L(plan_line_first, ws_tol, "F", .01, 20, .3, .01, tf(crit_every_xs), 5, "T", "F"))
    o.append("Section - Expansion and Contraction Coefficients")
    o.append(L(contraction, expansion, 1))
    o.append("Section - Job Control")
    o.append(L(1, 1, 1, "F", "F", 1))
    o.append("Section - Flow Data")
    for p in profiles:
        o.append(L(1, 0) + p["name"])
        o.append(L(p["Q"], 1))
    o.append("Section - Flow and Seasonal Roughness Flag (plan)")
    o.append(L("F", "F"))
    o.append("Section - Junction Information")
    o.append("Section - Reach Boundaries")
    o.append(L("T", "T", 1, nn) + "        " + reach.ljust(16) + "       F       F")

    def bc(b):
        if b is None:
            return L(0, 0) + " " * 8
        kind, v = b
        if kind == "ws":
            return L(1, v) + " " * 8
        if kind == "normal":
            return L(3, 0, v)
        raise ValueError(kind)
    for p in profiles:
        o.append(bc(p.get("up")))
    for p in profiles:
        o.append(bc(p["dn"]))
    o.append("Section - Encroachment Data")
    o.append("Section - Observed Water Surface Data")
    for i, w in enumerate(observed or []):
        o.append(L(i + 1) + " " * 15 + "F")
        o.append(L(w, "3.4E38"))
    for s in ("Roughness Change Factors", "Breach Data", "Storage Area Data",
              "Storage Area Connection Data", "Pump Station Data", "River Reach Data"):
        o.append("Section - " + s)
    for nd in nodes:
        lob, ch, rob = nd["lengths"]
        o.append("NODE" + "   1" + reach.ljust(16) + nd["rs"].ljust(8) + L(lob, ch, rob, 0)
                 + " " * 24 + nd["plot"][0].rjust(8) + " " * 8 + nd["plot"][1].rjust(8))
        o.append(L(1, "F"))
        o.append(L(len(nd["xy"])))
        flat = [v for pt in nd["xy"] for v in pt]
        for i in range(0, len(flat), 10):
            o.append(L(*flat[i:i + 10]))
        o.append("Section - XS Manning's/Roughness Data")
        o.append(L(len(nd["n"]), "F", "F", 0))
        flat = [v for pt in nd["n"] for v in pt]
        for i in range(0, len(flat), 10):
            o.append(L(*flat[i:i + 10]))
        o.append(L(None, None, None, None, "F", "F", nd["banks"][0], nd["banks"][1], "F", "F"))
        o.append(L(0, 0, "F"))
        o.append(L(0, "F"))
    text = "\n".join(o) + "\n"
    with open(path, "w") as f:
        f.write(text)
    return text


def run(r01, hdf_python_ok=True):
    """Run RasSteady on <base>.r01 in its own directory; return (water surface
    array [profile, section] in the file's units, section labels, log text)."""
    import h5py
    d, name = os.path.split(os.path.abspath(r01))
    base = name[:-4]
    hdf = os.path.join(d, base + ".p01.tmp.hdf")
    with h5py.File(hdf, "w") as f:
        f.create_group("Geometry")
    env = dict(os.environ, LD_LIBRARY_PATH=f"{RAS}/libs:{RAS}/libs/mkl:{RAS}/libs/rhel_8")
    p = subprocess.run([RAS + "/bin/RasSteady", name], cwd=d, env=env, capture_output=True, text=True,
                       timeout=3600)
    log = p.stdout + p.stderr
    with open(os.path.join(d, base + ".log"), "w") as f:
        f.write(log)
    if "Finished Steady Flow Simulation" not in log:
        raise RuntimeError("RasSteady did not finish; see " + os.path.join(d, base + ".log"))
    with h5py.File(hdf, "r") as f:
        ws = f[HDF_WS][:].astype(float)
        att = f["Results/Steady/Output/Geometry Info/Cross Section Attributes"][:]
        names = [a.decode().strip() for a in f["Results/Steady/Output/Output Blocks/Base Output/"
                                                "Steady Profiles/Profile Names"][:]]
    labels = [a["Station"].decode().strip() for a in att]
    return ws, labels, names, log


def parse_r01_nodes(path):
    """Read the NODE records of a single-reach GUI .r01 (for the self-test)."""
    lines = open(path).read().replace("\r", "").split("\n")
    nodes, i = [], 0
    fl = lambda s: [s[j:j + 8] for j in range(0, len(s), 8)]
    num = lambda s: None if not s.strip() else (int(s) if s.strip().lstrip("-").isdigit() else float(s))
    while i < len(lines):
        l = lines[i]
        if l.startswith("NODE"):
            f = fl(l)
            nd = dict(rs=l[24:32].strip(), lengths=tuple(num(x) for x in (l[32:40], l[40:48], l[48:56])),
                      plot=(l[88:96].strip(), l[104:112].strip()))
            npt = int(lines[i + 2]); vals = []; j = i + 3
            while len(vals) < 2 * npt:
                vals += [num(x) for x in fl(lines[j])]; j += 1
            nd["xy"] = list(zip(vals[0::2], vals[1::2]))
            j += 1                                                   # Manning header
            nm = int(lines[j][:8]); j += 1; vals = []
            while len(vals) < 2 * nm:
                vals += [num(x) for x in fl(lines[j])]; j += 1
            nd["n"] = list(zip(vals[0::2], vals[1::2]))
            bl = fl(lines[j]); nd["banks"] = (num(bl[6]), num(bl[7]))
            nodes.append(nd); i = j + 3
        else:
            i += 1
    return nodes


if __name__ == "__main__" and sys.argv[1:2] == ["selftest"]:
    src = sys.argv[2]
    ref = open(src).read().replace("\r", "")
    nodes = parse_r01_nodes(src)
    obs = [float(lines.split()[0]) for lines in
           ref.split("Section - Observed Water Surface Data\n")[1].split("Section - Roughness")[0].split("\n")
           if "3.4E38" in lines]
    out = os.path.expanduser("~/models/HEC-RAS/work/selftest_MIXED.r01")
    txt = write_r01(out, title="Mixed", reach="Mixed Reach", nodes=nodes, regime="mixed",
                    crit_every_xs=True, observed=obs, contraction=.1, expansion=.3,
                    profiles=[dict(name="PF 1", Q=500, up=("normal", .01), dn=("normal", .000586)),
                              dict(name="PF 2", Q=1000, up=("normal", .01), dn=("normal", .000586))])
    rl, tl = ref.split("\n"), txt.split("\n")
    diffs = [(k + 1, a, b) for k, (a, b) in enumerate(zip(rl, tl)) if a.rstrip() != b.rstrip()]
    print(f"GUI file {src}: {len(rl)} lines; written: {len(tl)} lines")
    print(f"byte-identical: {ref == txt}; lines differing (trailing blanks ignored): {len(diffs)}")
    for k, a, b in diffs[:20]:
        print(f"  line {k}\n    GUI   |{a}|\n    script|{b}|")
