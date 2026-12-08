"""phi at the creek's last node (9) on the light Y at +1.0 m, fit 10/3 (the default fitted weight), no
floor, from the solver's start: old rows and new rows, junction "level" and "energy".
Run from this folder: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow python phi9.py"""
import warnings
warnings.simplefilter("ignore")
import measure as M
for junction in ("level", "energy"):
    for new in (False, True):
        s = M.make(junction, 1.0, None, None, new)
        o = s.solve_flow(stability_floor=None, friction_fit=10 / 3, store=False)
        print("%-6s %s: phi9 %.6f Q_c9 %+.4f ws9 - ws10 %+.6f m ws14 - level %+.6f m" % (
            junction, "new" if new else "old", o["floodplain_share"][9], o["discharge_channel"][9],
            o["water_surface"][9] - o["water_surface"][10], o["water_surface"][14] - float(s.water_level)))
