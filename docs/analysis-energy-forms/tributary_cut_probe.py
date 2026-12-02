"""The channel-less tributary of tests/test_dynamic_confluence.py (three cells
stripped at the junction, steps of 5 yr, 200 steps) by energy form and face
rule: channels formed and erased, which cells have no channel at the end, and
when each forming or erasing happened.
Arguments: energy form; face rule; "plain" or "through" (upwind2: the cell's own
load beside a channel-less cell, or the three-cell slope through it).
Run: PYTHONPATH=../../src:../../tests python tributary_cut_probe.py step upwind2 plain"""
import sys, warnings
import numpy as np
import test_dynamic_confluence as T
warnings.simplefilter("ignore")
form, rule, beside = sys.argv[1:4]
ncells = int(sys.argv[4]) if len(sys.argv) > 4 else 3; steps = int(sys.argv[5]) if len(sys.argv) > 5 else 200
s = T._twin_tributaries_one_without_a_channel(ncells)
s._energy_form, s._face_rule, s._face_plain_beside_closed = form, rule, beside == "plain"
import os
if os.environ.get("KAPPA"): s._face_kappa = float(os.environ["KAPPA"]); form += " kappa %g" % s._face_kappa
if os.environ.get("RATIO"): s._face_ratio = os.environ["RATIO"]   # of the law face: power | bounded
if os.environ.get("LOGFACE"):   # the three-cell slope on logarithms of the loads; negative trial loads not refused
    s._face_log, s._refuse_negative_loads = True, False
if os.environ.get("LOGFLOOR"): s._face_log_floor = float(os.environ["LOGFLOOR"])
events = []; formed = erased = 0
newton = s._newton; trace = []
def watched(step, *a, **k):          # the erasures that _march will make, with their reasons
    out = newton(step, *a, **k); zt, zf, h, b, ok = out[:5]
    if ok:
        H1, B = zf - zt, s._Bn
        for j in np.flatnonzero(~s._closed & ((H1 < 1e-4) | (b >= 0.99 * B) | (b <= 2.0 * H1 * (1.0 + 1e-3)))):
            trace.append("cell %d erased: %s; bank %.3f m (was %.3f), width %.1f m (was %.1f) of valley %.0f, depth %.3f m; neighbors' banks %.3f, %.3f m" % (
                j, "filled" if H1[j] < 1e-4 else "valley-wide" if b[j] >= 0.99 * B[j] else "too narrow", H1[j], (s.z_f - s.z_t)[j], b[j], s.b[j], B[j], h[j], H1[j - 1], H1[min(j + 1, s._n - 1)]))
    return out
s._newton = watched
for k in range(steps):
    s.evolve(1, 5 * T.YR); formed += s.last_births; erased += s.last_erased
    if s.last_births or s.last_erased: events.append("%d yr: +%d -%d (parts %d)" % (5 * (k + 1), s.last_births, s.last_erased, s.last_substeps))
print("%s %s %s, %d cells stripped, %d yr: formed %d, erased %d; without a channel at the end: %s" % (form, rule, beside, ncells, 5 * steps, formed, erased, list(map(int, np.flatnonzero(s._closed)))))
print("   ", "; ".join(events[:14]), "..." if len(events) > 14 else "")
j0, j1 = T.NT - 1, 2 * T.NT - 1
for line in trace[:8]: print("    " + line)
print("    junction cells of the twins: floodplain %.4f %.4f m, width %.2f %.2f m" % (s.z_f[j0], s.z_f[j1], s.b[j0], s.b[j1]))
