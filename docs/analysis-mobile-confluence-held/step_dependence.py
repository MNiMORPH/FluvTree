"""
Does the outcome of a raised supply (mobile_confluence.py's case, energy
junction, defaults) depend on the length of the step? The same 1 yr is taken
in steps of 1, 0.5, 0.25, 0.1 and 0.05 yr (each under a hard limit of 300 s,
signal.alarm), and then 10 yr in steps of 1 and of 0.1 yr. Printed per run:
how it ended, steps done, parts, failed solves, the thalweg change [m] at
the node nearest x = 0, 100, 1500 m of tributary 1 and 2100 m of the trunk,
and the least bank height [m] with its segment and x.
Run: PYTHONPATH=src python docs/analysis-mobile-confluence-held/step_dependence.py RATIO DX FACTOR [TOTAL:DT ...]
(the optional pairs replace the list of runs above).
"""
import os
import signal
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mobile_confluence as M          # noqa: E402

ratio, dx, factor = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
print(__doc__)
print("case %s dx %g, supply of tributary 1 x %r" % (ratio, dx, factor))


def out_of_time(*_):
    raise TimeoutError("time limit of 300 s")


RUNS = [tuple(float(v) for v in a.split(":")) for a in sys.argv[4:]] or [
    (1, 1.0), (1, 0.5), (1, 0.25), (1, 0.1), (1, 0.05), (10, 1.0), (10, 0.1)]
for total, dt in RUNS:
    s, supply = M.held(ratio, dx, "energy", "defaults")
    s.network.set_Q_s_0(supply[s._segs[1]] * factor, head=s._segs[1])
    tally = dict(fail=0)
    newton = s._newton

    def counted(a, b, c):
        out = newton(a, b, c)
        tally["fail"] += 0 if out[4] else 1
        return out
    s._newton = counted
    x1 = np.asarray(s.network.get_segment_field(s._segs[1], "x"), float)
    x2 = np.asarray(s.network.get_segment_field(s._segs[2], "x"), float)
    nodes = [int(s._starts[1]) + int(np.argmin(np.abs(x1 - v))) for v in (0.0, 100.0, 1500.0)]
    nodes.append(int(s._starts[2]) + int(np.argmin(np.abs(x2 - 2100.0))))
    zt0 = s.z_t.copy()
    nt = int(round(total / dt))
    done, parts, note = 0, 0, "ran"
    signal.signal(signal.SIGALRM, out_of_time)
    signal.alarm(300)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for _ in range(nt):
                s.evolve(1, dt * M.YR)
                done += 1
                parts += s.last_substeps
    except Exception as e:                           # noqa: BLE001
        note = "%s: %s" % (type(e).__name__, str(e)[:160])
    signal.alarm(0)
    H = s.z_f - s.z_t
    j = int(np.argmin(H))
    print("%2g yr in steps of %5.3f yr: %d/%d steps, parts %d, fail %d | dzt %s | H min %.4f at seg %d x %g | %s"
          % (total, dt, done, nt, parts, tally["fail"],
             " ".join("%+.4f" % (s.z_t[k] - zt0[k]) for k in nodes), H[j], *M.where(s, j), note))
    sys.stdout.flush()
