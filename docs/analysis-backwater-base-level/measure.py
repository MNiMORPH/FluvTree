"""
The numbers behind the tolerances of tests/test_backwater_base_level.py, and a
smoke run of the compound channel. Run from the worktree root:
    PYTHONPATH=src python docs/analysis-backwater-base-level/measure.py
"""
import sys
import warnings

import numpy as np

sys.path.insert(0, "tests")
import test_backwater_base_level as T          # noqa: E402
from fluvtree.processes import SandBed        # noqa: E402

YR = T.YR


def z(net):
    return np.asarray(net.get_segment_field(0, "z"), float)


print("reach of the tests: %d nodes, dx %g m, S0 %g, Q %g m3/s, valley %g m "
      "(wall-bound; self-formed width %.1f m), normal depth %.3f m, Q_s_0 %.6g m3/s"
      % (T.N, T.DX, T.S0, T.Q, T.B, float(T.SAND.channel_width(T.Q, T.S0)),
         float(T.SAND.flow_depth_fixed_width(T.Q, T.S0, T.B)), T.QS0))

print("\n[fall at normal depth everywhere] base level falls 0.1 m in 1000 yr, 20 steps "
      "of 50 yr, normal outlet")
for years in (1000, 10000):
    def fall(t):
        return -0.1 * t / (years * YR)
    bed = [z(T._run(level, fall, nt=20, dt=years / 20 * YR)[0])
           for level in ("normal", None)]
    print("  fall over %5d yr: max |z backwater - z normal flow| = %.4e m; largest "
          "bed change under normal flow = %.4f m"
          % (years, np.max(np.abs(bed[0] - bed[1])),
             np.max(np.abs(bed[1] - T.S0 * (T.X_BL - T.X)))))

print("\n[the water surface at base level moves with the bed] level 3.1 m over "
      "z_bl 0.7 m, base level falls 0.1 m in 200 yr, 4 steps of 50 yr")
for rock in (False, True):
    rn, s = T._run(3.1, T._fall, rock, z_bl=0.7, step_control=False)
    h = s.hydraulics.solve(z(rn), s._valley_width(z(rn)))[0]
    print("  rock %-5s: z_bl %.17g, water_surface_bl %.17g; max |h written - h of a "
          "fresh solve| = %.2e m"
          % (rock, T._at_base_level(rn, "z_bl"), T._at_base_level(rn, "water_surface_bl"),
             np.max(np.abs(rn.get_segment_field(0, "h") - h))))

print("\n[z_bl set between calls against evolve(base_level=f)] normal outlet, "
      "4 calls of one step of 50 yr")
for tol in (1e-6, 1e-10):
    for rock in (False, True):
        kw = dict(step_control=False, tol=tol)
        ref, _ = T._run("normal", T._fall, rock, z_bl=0.7, **kw)
        held, _ = T._run("normal", None, rock, z_bl=0.7, **kw)
        rn, s = T._run("normal", None, rock, z_bl=0.7, nt=0)
        t = 0.0
        for _ in range(4):
            t += 50 * YR
            rn.set_z_bl(T._fall(t))
            s.evolve(1, 50 * YR, **kw)
        print("  tol %g, rock %-5s: max |z between calls - z in call| = %.3e m; "
              "max |z in call - z with base level held| = %.3e m"
              % (tol, rock, np.max(np.abs(z(rn) - z(ref))),
                 np.max(np.abs(z(ref) - z(held)))))

print("\n[compound channel, smoke run] SandBed(backwater=True, floodplain=True), "
      "4 steps of 50 yr; no test of its own")
for level in (8.1, "normal"):
    for bl in (None, T._fall):
        rn = T._net()
        p = SandBed(rn, water_level=level, base_level=bl, floodplain=True, **T.KW)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p.step(50 * YR, nt=4)
        print("  level %-8r base level %-5s: z_bl %.3f, water_surface_bl %r, "
              "warnings %d" % (level, "falls" if bl else "held",
                               T._at_base_level(rn, "z_bl"),
                               T._at_base_level(rn, "water_surface_bl"), len(w)))

print("\n[z_bl and water_surface_bl set between calls against evolve(base_level=f)] "
      "level 3.1 m over z_bl 0.7 m, 4 calls of one step of 50 yr, tol 1e-10")
kw = dict(step_control=False, tol=1e-10)
ref, _ = T._run(3.1, T._fall, z_bl=0.7, **kw)
rn, s = T._run(3.1, None, z_bl=0.7, nt=0)
t = 0.0
for _ in range(4):
    t += 50 * YR
    rn.set_z_bl(T._fall(t))
    rn.set_water_surface_bl(3.1 + (T._fall(t) - 0.7))
    s.evolve(1, 50 * YR, **kw)
print("  max |z between calls - z in call| = %.3e m; water_surface_bl %.17g against "
      "%.17g" % (np.max(np.abs(z(rn) - z(ref))), T._at_base_level(rn, "water_surface_bl"),
                 T._at_base_level(ref, "water_surface_bl")))
