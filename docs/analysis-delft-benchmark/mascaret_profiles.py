"""MASCARET's side, rerun to keep its whole water-surface profile: the same set-up as
../analysis-mascaret-check/mascaret_side.py (steady kernel SARAP through TelApy; two
cross-sections, at x = 0 and at base level, linearly interpolated; sections every
DX = 100 m; Strickler 1 / n in channel and floodplain; MASCARET's Debord composition,
as in that script's steering file), reading the case_<name>_m1.json written here by
../analysis-mascaret-check/ours.py.  Writes mascaret_<name>.json: x [m] and water
level [m] at MASCARET's sections, and the floodplain's share of the discharge.
Run: conda run -n mascaret python mascaret_profiles.py"""
import json, os, shutil
import numpy as np
from telapy.api.masc import Mascaret

HERE = os.path.dirname(os.path.abspath(__file__))
DX = 100.0
TEMPLATE = os.path.join(HERE, "..", "analysis-mascaret-check", "sarap_template.xcas")
print(__doc__)
tpl = open(TEMPLATE).read()
for name in ("normal_flow", "drawdown", "backwater_overbank"):
    g = json.load(open(os.path.join(HERE, f"case_{name}_m1.json")))
    xbl, b, B, bank = g["x_bl"], g["b"], g["B"], g["bank"]
    wd = os.path.join(HERE, f"work_mascaret_{name}")
    shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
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
    json.dump(dict(name=name, x=xm.tolist(), water=z.tolist(), floodplain_share=(q2 / g["Q"]).tolist()),
              open(os.path.join(HERE, f"mascaret_{name}.json"), "w"))
    print(f"{name}: {n} sections every {xm[1] - xm[0]:g} m; water level at x = 0: {z[0]:.4f} m, "
          f"at x = {xm[-1]:.0f} m: {z[-1]:.4f} m")
