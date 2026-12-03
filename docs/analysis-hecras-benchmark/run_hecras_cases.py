"""HEC-RAS (Linux RasSteady 6.6) on the MASCARET check cases of
../analysis-mascaret-check: the same section, discharge, roughness and water level
at base level.

Section (from case_<name>_m<m>.json): rectangular channel of width b in the middle
of a flat floodplain, total valley width B, vertical valley walls 60 m high (as in
mascaret_side.py), channel bed z_t falling linearly from x = 0 to base level at
x_bl, floodplain z_t + bank.  Manning n in channel and floodplain.  Bank stations
at the channel edges, so HEC-RAS divides the section into left floodplain,
channel and right floodplain (its default conveyance method).  Reach lengths equal
in all three parts.  One plan per spacing, three profiles: the levels at base
level of the drawdown, normal-flow and overbank-backwater cases.  Subcritical,
known water surface at the section at x_bl, no upstream boundary needed.

Sections: at FluvTree's cell centers of each resolution (2 km, 1 km, 500 m) plus
one at x_bl; and every 100 m (MASCARET's spacing).

Option sets (each printed with its run):
  "hec_default": contraction 0.1, expansion 0.3, standard-step tolerance 0.01 ft
                 (the GUI defaults, as in EX1.r01)
  "no_minor_loss": contraction 0, expansion 0, tolerance 0.01 ft
  "no_minor_loss_tight": contraction 0, expansion 0, tolerance 0.0001 ft
The last two were PROPOSALS (not asked for): FluvTree's energy equation has no
contraction or expansion loss, and 0.01 ft = 3 mm is the size of the differences
being measured.  Measured 2026-12-03: all three give the same water surface to the
last bit (max difference 0.0 m, every spacing and profile), and the energy balance
read back from the output holds with no contraction/expansion term (REPORT.md,
section 7): with a script-written .r01 these fields do not reach the computation.
So only "hec_default" is run by default; `--all-options` runs the three again.

Writes hecras_<spacing>_<option>.json here (water level in m at every section, by
profile) and the run files under ~/models/HEC-RAS/work/cases/.
Run: /home/awickert/anaconda3/envs/gom-data/bin/python run_hecras_cases.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from hecras_r01 import FT, CFS, RAS, write_r01, run  # noqa: E402

MAS = os.path.join(HERE, "..", "analysis-mascaret-check")
WORK = os.path.expanduser("~/models/HEC-RAS/work/cases")
CASES = ("drawdown", "normal_flow", "backwater_overbank")
WALL = 60.0                                                  # m, valley-wall height above floodplain (mascaret_side.py)
OPTIONS = {"hec_default": dict(contraction=.1, expansion=.3, ws_tol=.01),
           "no_minor_loss": dict(contraction=0, expansion=0, ws_tol=.01),
           "no_minor_loss_tight": dict(contraction=0, expansion=0, ws_tol=.0001)}

print(__doc__)
print("engine:", RAS + "/bin/RasSteady")
g = {c: json.load(open(os.path.join(MAS, f"case_{c}_m1.json"))) for c in CASES}
G = g["drawdown"]
for k in ("b", "B", "Q", "manning_n", "bank", "x_bl", "z_bl_floodplain"):
    assert all(g[c][k] == G[k] for c in CASES), k
b, B, Q, n, bank, xbl = G["b"], G["B"], G["Q"], G["manning_n"], G["bank"], G["x_bl"]
zt0, ztbl = G["z_t"][0], G["z_bl_floodplain"] - bank
print(f"inputs: b {b!r} m, B {B!r} m, Q {Q!r} m3/s, n {n!r}, bank {bank!r} m, x_bl {xbl!r} m, "
      f"bed at x=0 {zt0!r} m, bed at x_bl {ztbl!r} m (z_bl_floodplain - bank); "
      f"levels at base level: " + ", ".join(f"{c} {g[c]['level_bl']!r} m" for c in CASES))
zt = lambda x: zt0 + (ztbl - zt0) * np.asarray(x) / xbl

spacings = {}
for m in (1, 2, 4):
    c = json.load(open(os.path.join(MAS, f"case_drawdown_m{m}.json")))
    x = np.asarray(c["x"])
    print(f"m={m}: {len(x)} cell centers, largest |z_t(json) - linear bed| = "
          f"{np.abs(np.asarray(c['z_t']) - zt(x)).max():.2e} m")
    spacings[int(round(2000 / m))] = np.append(x, xbl)
spacings[100] = np.arange(0.0, xbl + 1.0, 100.0)

wf = 0.5 * (B - b)
for dx, xs in spacings.items():
    nodes = []
    for i, x in enumerate(xs):
        t = zt(x) / FT; f = (zt(x) + bank) / FT; top = (zt(x) + bank + WALL) / FT
        s1, s2, s3 = wf / FT, (wf + b) / FT, B / FT
        L = None if i == len(xs) - 1 else (xs[i + 1] - x) / FT
        nodes.append(dict(rs=f"{xbl - x:.0f}", lengths=(L, L, L),
                          xy=[(0, top), (0, f), (s1, f), (s1, t), (s2, t), (s2, f), (s3, f), (s3, top)],
                          n=[(0, n), (s1, n), (s2, n)], banks=(s1, s2),
                          plot=("0.5", f"{1 - x / xbl:.3f}")))
    profiles = [dict(name=c[:12], Q=Q / CFS, up=None, dn=("ws", g[c]["level_bl"] / FT)) for c in CASES]
    for opt, kw in OPTIONS.items():
        if opt != "hec_default" and "--all-options" not in sys.argv:
            continue
        d = os.path.join(WORK, f"dx{dx}_{opt}"); os.makedirs(d, exist_ok=True)
        r01 = os.path.join(d, "case.r01")
        write_r01(r01, title=f"FluvTree check dx {dx} m {opt}", reach="Sand", nodes=nodes,
                  profiles=profiles, **kw)
        ws, labels, names, log = run(r01)
        assert labels == [nd["rs"] for nd in nodes], "section order"
        out = dict(spacing_m=dx, option=opt, options=kw, x=xs.tolist(), x_bl=xbl,
                   profiles=names, water_m={c: (ws[k] * FT).tolist() for k, c in enumerate(CASES)},
                   r01=r01, engine="HEC-RAS 6.6 RasSteady (Linux_RAS_v66.zip)")
        json.dump(out, open(os.path.join(HERE, f"hecras_{dx}_{opt}.json"), "w"))
        warn = [l.strip() for l in log.split("\n") if ("WARN" in l.upper() or "ERROR" in l.upper())
                and "HDF5" not in l and "H5" not in l]
        print(f"dx {dx:5d} m {opt:20s}: {len(xs)} sections; profiles {names}; "
              f"water level at x=0 [m]: " + ", ".join(f"{ws[k][0] * FT:.4f}" for k in range(len(CASES)))
              + f"; at the last section above x_bl: " + ", ".join(f"{ws[k][-2] * FT:.4f}" for k in range(len(CASES)))
              + f"; log lines with WARN/ERROR (HDF5 diag excluded): {len(warn)}")
