"""MASCARET's side of the check: the same fixed bed, steady kernel (SARAP), through
TelApy.  Reads case_<name>_m<m>.json (ours.py), writes MASCARET's files into
work_<name>/ (two cross-sections, at the head and at base level, between which
MASCARET interpolates; sections every `DX` m), runs it, and prints the two water
surfaces at FluvTree's cell centers.

Section: rectangular channel of width b in the middle of a flat floodplain of
total width B - b, vertical valley walls.  Strickler coefficient 1 / n in channel
and floodplain.  MASCARET composes channel and floodplain by the Debord formula
(compositionLits = 1), FluvTree by the divided-channel method; in bank the two are
the same resistance law.  Columns: x [km]; water level, MASCARET [m]; FluvTree
minus MASCARET [mm] on cells of 2 km, 1 km and 500 m.
Run: conda run -n mascaret python mascaret_side.py"""
import json, os, shutil, sys
import numpy as np
from telapy.api.masc import Mascaret
DX = 100.0
TAG = "_debord" if "debord" in sys.argv[1:] else ""     # FluvTree's side with the Debord formula
print(__doc__)
print("FluvTree's files: case_<name>_m<m>%s.json" % TAG)
tpl = open("sarap_template.xcas").read()
for name in ("normal_flow", "drawdown", "backwater_overbank"):
    c = {m: json.load(open(f"case_{name}_m{m}{TAG}.json")) for m in (1, 2, 4)}
    g = c[1]; xbl, b, B, bank = g["x_bl"], g["b"], g["B"], g["bank"]
    wd = f"work_{name}"; shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
    zt0 = g["z_t"][0]; zt1 = g["z_bl_floodplain"] - bank; wf = 0.5 * (B - b); top = 60.0
    with open(f"{wd}/geometrie", "w") as f:
        for tag, x, zt in (("AMONT", 0.0, zt0), ("AVAL", xbl, zt1)):
            zf = zt + bank
            f.write(f"PROFIL Bief_1 {tag}_BIEF {x:.1f}\n")
            for y, z, t in ((0, zf + top, "T"), (0, zf, "T"), (wf, zf, "B"), (wf, zt, "B"), (wf + b, zt, "B"),
                            (wf + b, zf, "B"), (B, zf, "T"), (B, zf + top, "T")):
                f.write(f"{y:.3f} {z:.6f} {t}\n")
    open(f"{wd}/hydrogramme.loi", "w").write(f"# loi_1_hydrogramme\n# Temps (s) Debit\n S\n 0.0 {g['Q']}\n 45000.0 {g['Q']}\n")
    open(f"{wd}/limnigramme.loi", "w").write(f"# loi_2_limnigramme\n# Temps (s) Cote\n S\n 0.0 {g['level_bl']:.6f}\n 50000.0 {g['level_bl']:.6f}\n")
    K = 1.0 / g["manning_n"]
    x = tpl
    for a, bb in (("<abscFin>4990.0</abscFin>", f"<abscFin>{xbl:.1f}</abscFin>"),
                  ("<absFinZone>4990.0</absFinZone>", f"<absFinZone>{xbl:.1f}</absFinZone>"),
                  ("<coefLitMin>90.0</coefLitMin>", f"<coefLitMin>{K:.6f}</coefLitMin>"),
                  ("<coefLitMaj>20.0</coefLitMaj>", f"<coefLitMaj>{K:.6f}</coefLitMaj>"),
                  ("<nbPas>101</nbPas>", "<nbPas>801</nbPas>"), ("<valeursPas>0.1</valeursPas>", "<valeursPas>0.025</valeursPas>"),
                  ("<pasEspacePlage>10.0</pasEspacePlage>", f"<pasEspacePlage>{DX}</pasEspacePlage>")):
        assert x.count(a) == 1, a
        x = x.replace(a, bb)
    open(f"{wd}/sarap.xcas", "w").write(x)
    here = os.getcwd(); os.chdir(wd)
    m = Mascaret(log_level='ERROR'); m.create_mascaret(iprint=0)
    m.import_model(['sarap.xcas', 'geometrie', 'hydrogramme.loi', 'limnigramme.loi', 'sarap.lis', 'sarap_ecr.opt'],
                   ['xcas', 'geo', 'loi', 'loi', 'listing', 'res'])
    n = m.get_var_size('Model.X')[0]
    xm = np.array([m.get('Model.X', i) for i in range(n)])
    m.init_hydro([g["level_bl"] + 5.0] * n, [g["Q"]] * n)
    m.compute(0.0, 1.0, 1.0)
    z = np.array([m.get('State.Z', i) for i in range(n)])
    q2 = np.array([m.get('State.Q2', i) for i in range(n)])
    m.delete_mascaret(); os.chdir(here)
    print(f"\n== {name}: level at base level {g['level_bl']:.4f} m; MASCARET {n} sections every {xm[1] - xm[0]:g} m")
    zi = {mm: np.interp(c[mm]["x"], xm, z) for mm in c}
    q2i = np.interp(c[1]["x"], xm, q2) / g["Q"]
    print("     x      MASCARET   2 km    1 km   500 m  | floodplain's share of the water: MASCARET, FluvTree (2 km)")
    d = {mm: (np.array(c[mm]["water"]) - zi[mm]) * 1000 for mm in c}
    for k in list(range(0, 101, 10)) + [96, 98, 99, 100]:
        print(f"{c[1]['x'][k] / 1000:7.0f} {zi[1][k]:11.4f} {d[1][k]:7.1f} {d[2][2 * k]:7.1f} {d[4][4 * k]:7.1f}  | {q2i[k]:.4f} {c[1]['phi'][k]:.4f}")
    print("largest |difference| [mm]: " + ", ".join(f"{2000 // mm} m cells {np.abs(d[mm]).max():.1f}" for mm in c))
