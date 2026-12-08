"""
Diagnosis of the aggrading cobble case (dyn-up-agg of critical_runs.py: cobble
D 300 mm, Q 1,000 m3/s, S 0.04, width on its law, supply 1.25 times the head's
own load), solver defaults, 1,000-m nodes (10 nodes), steps of 1 yr.
After each step: parts, failed solves, channels erased and formed
(``last_events``, ``last_births``), and at every node: thalweg change since the
start [m], bank height H [m], channel width b [m], depth h [m], whether the
cell has no channel, Froude number of the channel flow, Shields number of the
channel over the critical one, and the channel's and the floodplain's load
over the supply.
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed [XI=1] [RESET=1] python docs/analysis-floor-mobile-bed/agg_diag.py [dx] [nt] [supply]
"""
import sys
import warnings
import numpy as np
import steep_cases as SC
from test_dynamic_against_base import YR

dx = float(sys.argv[1]) if len(sys.argv) > 1 else 1000.0
nt = int(sys.argv[2]) if len(sys.argv) > 2 else 6
supply = float(sys.argv[3]) if len(sys.argv) > 3 else 1.25
s, x = SC.make("dynamic", "uniform", dx, 10000.0, supply=supply)
import os
if os.environ.get("RESET") == "1":                 # the trial avulsion reset (aggradation rate / depth)
    s._reset_rate = True
    print("avulsion reset as a rate: on")
if os.environ.get("XI"):                            # another exchange fraction than the case's 0.1
    s.Xi = float(os.environ["XI"])
    print("Xi set to %g (k_n stays %g)" % (s.Xi, s.k_n))
c = s.closure
z0 = s.z_t.copy()
Qs0 = float(np.sum(s.boundary_fluxes()[0]))
fails = [0]
newton = s._newton


def counted(*a):
    out = newton(*a)
    fails[0] += int(not out[4])
    return out


s._newton = counted


def show(label):
    H = s.z_f - s.z_t
    sec = s._section(s.h, H, s.b)
    closed = s._closed if s._closed is not None else np.zeros(s._n, bool)
    print(label)
    print("   x[km]   dz_t      H       b       h  closed    Fr   tau*/tau*c   Qc/Qs0   Qf/Qs0   keys")
    tau = sec.get("shields", None)
    for i in range(0, s._n, max(1, s._n // 10)):
        print("  %6.1f %7.2f %6.3f %7.1f %7.3f %6s %6.2f %9s %8.3f %8.3f" % (
            x[i] / 1e3, s.z_t[i] - z0[i], H[i], s.b[i], s.h[i], bool(closed[i]),
            sec["Fr"][i] if "Fr" in sec else np.nan,
            ("%.3f" % (tau[i] / c.tau_star_c)) if tau is not None else "n/a",
            sec["Qc"][i] / Qs0, sec["Qf"][i] / Qs0), flush=True)


print(__doc__)
print("section keys:", sorted(s._section(s.h, s.z_f - s.z_t, s.b).keys()))
print("supply Q_s_0 = %.4g m3/s; closure attributes: %s" % (Qs0, [k for k in vars(c) if "tau" in k or "eps" in k]))
show("start")
for k in range(nt):
    fails[0] = 0
    note = ""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            s.evolve(1, YR)
        except Exception as e:                      # noqa: BLE001
            note = type(e).__name__ + ": " + str(e)[:200]
    show("step %d: parts %s, failed solves %d, events %s, births %s, least part %.3g yr %s" % (
        k + 1, s.last_substeps, fails[0], s.last_events, getattr(s, "last_births", "?"),
        (min(s.last_substep_lengths) / YR) if len(s.last_substep_lengths) else np.nan, note))
    if note:
        break
