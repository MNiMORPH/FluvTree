"""Controls proposed by the literature reading (HECRAS_MASCARET.md): the light Beaver Y, divided channel,
one 0.1-yr step and the same 0.1 yr in 200 steps, from the solver's normal-flow start. Settings:
  exact    fitted weight 10/3, `_fit_length` "exact" (the default length)
  section  fitted weight 10/3, `_fit_length` "section"
  psi1     no fit, constant friction weight 1 (Courlis's upstream-only friction slope)
  debord   as exact, floodplain_interaction="debord" (MASCARET's ramp of channel conveyance over the banks)
  debord1  as psi1, with Debord
Printed: dz_t at creek nodes 5-9, flips (sign changes of successive differences > 1 mm), and max |one step -
200 steps|. Run from this folder."""
import os, sys, time, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src")); sys.path.insert(0, os.path.join(HERE, "..", "analysis-two-flow"))
import beaver_y as BY
YR = 3.15576e7
np.set_printoptions(precision=4, suppress=True, linewidth=200)
print(__doc__)

def flips(dz):
    d = np.diff(dz); d = d[np.abs(d) > 1e-3]
    return int(np.sum(np.sign(d[1:]) != np.sign(d[:-1])))

def run(setting, nsteps):
    net, _ = BY.build("divided")
    kw = dict(BY.KW)
    if setting.startswith("debord"):
        kw["floodplain_interaction"] = "debord"
    s = BY.E(net, BY.CL, resume=True, flow_parts="divided", **kw)
    if setting in ("exact", "section", "debord"):
        s._friction_fit = 10.0 / 3.0
        s._fit_length = "section" if setting == "section" else "exact"
    else:
        s._friction_fit = None; s._friction_weight = 1.0
    z0 = s.z_t.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            s.evolve(nsteps, 0.1 * YR / nsteps)
        except Exception as e:
            return None, str(e)[:60]
    return (s.z_t - z0)[5:10], ""

for setting in ("exact", "section", "psi1", "debord", "debord1"):
    t0 = time.time()
    one, e1 = run(setting, 1); ref, e2 = run(setting, 200)
    if one is None or ref is None:
        print("%-8s FAILED %s %s" % (setting, e1, e2), flush=True); continue
    print("%-8s one %s flips %d | 200 %s flips %d | max|diff| %.3f m (%.0f s)"
          % (setting, one, flips(one), ref, flips(ref), np.max(np.abs(one - ref)), time.time() - t0), flush=True)
