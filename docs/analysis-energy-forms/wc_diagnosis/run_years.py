"""Fill case (Wilcock and Crowe unless LAW is set; standard step; kappa from KAPPA,
default 0) for a fixed number of model years under a variant of the law face
(variants.VARIANTS), or "solver:<rule>" for the solver's own face rule
(law, upwind2), or "default" (centered, face sections).
Prints cumulative parts, solves, failed solves, cells without a channel each
year in YEARS_SHOWN, and a final line. Args: variant years.
Run: timeout 1500 python run_years.py w_mean2 30"""
import sys, os, time
import numpy as np
from common import make, YR
from variants import install, VARIANTS
name, years = sys.argv[1], int(sys.argv[2])
law = os.environ.get("LAW", "wilcock_crowe"); kappa = float(os.environ.get("KAPPA", "0"))
if name == "default": s = make(law, "section", -1.0, "centered")
elif name.startswith("solver:"): s = make(law, name.split(":")[1], kappa)
else: s = make(law, "law", kappa); install(s, *VARIANTS[name])
fails = [0]; solves = [0]; its = [0]; refused = [0]; orig = s._newton
def newton(*a, **k):
    out = orig(*a, **k); solves[0] += 1; its[0] += s.last_iterations
    if not out[4]:
        fails[0] += 1
        if not np.isfinite(out[5]): refused[0] += 1
    return out
s._newton = newton
low = [np.inf]; faces0 = s._faces          # least load at a face in any trial state (read only)
def watched(*a, **k):
    out = faces0(*a, **k); low[0] = min(low[0], float(np.min(out[0]["Qc"] + out[0]["Qf"]))); return out
s._faces = watched
t0 = time.time(); parts = 0; label = "%s, law %s, kappa %g" % (name, law, kappa)
for y in range(1, years + 1):
    s.evolve(nt=1, dt=YR); parts += s.last_substeps
    if y in (1, 2, 3, 6, 10, 20, 30, 40, 50, 60, 80, 100):
        H = s.z_f - s.z_t
        print("  %s: year %d: parts %d, solves %d, failed %d (first state refused %d), Newton iterations %d, cells without a channel %d, head H %.4f b %.3f, %.0f s" % (label, y, parts, solves[0], fails[0], refused[0], its[0], int(s._closed.sum()), H[0], s.b[0], time.time() - t0), flush=True)
print("FINAL %s: %d yr: parts %d, solves %d, failed %d (first state refused %d), Newton iterations %d, cells without a channel %d, max z_t %.4f m, least face load in any trial state %.3e m3/s, %.0f s" % (label, years, parts, solves[0], fails[0], refused[0], its[0], int(s._closed.sum()), float(np.max(s.z_t)), low[0], time.time() - t0), flush=True)
np.savez("end_%s_%s_k%g_%dyr.npz" % (name.replace(":", "-").replace("+", "_"), law, kappa, years), z_t=s.z_t, z_f=s.z_f, h=s.h, b=s.b, closed=s._closed)
