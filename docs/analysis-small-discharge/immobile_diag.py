"""
Why a held channel whose bed stops moving stops the run (static width).
The gravel confluence of tests/test_small_discharge.py (two tributaries of
5 km joining a trunk of 5 km, 1-km nodes, slope 0.005, 100 m3/s each, valley
500 m, Xi 0.1), the width held at the width law's balance at the start. Two
steps of 20 yr, then tributary 1 at f of its discharge and one step.
Variants: the solver as it stands; with the face rule "centers" in place of
"law" (the load at a face from the two cells' own loads, no ratios).
Printed: whether the step ran (at most 60 s inside it), its parts; before the
step, per node, the Shields number of the channel over critical and the
channel's load [m3/s]; and after a few of the accepted parts, the node of
least bank height with its bank height, depth and thalweg.
Run: PYTHONPATH=src:tests python docs/analysis-small-discharge/immobile_diag.py [f ...]
"""
import signal
import sys
import time
import warnings
import numpy as np
import test_small_discharge as T
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

YR = 3.15576e7
LIMIT = 60          # seconds allowed inside the step
C = GravelClosure(D=0.03)


def build():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(T._network(), C, Xi=0.1, k_w=4.880e-4)
        for si, seg in enumerate(s._segs):
            sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
            s.network.set_segment_field(seg, "b_engineered", s.b[sl].copy())
        s = EvolvingChannelSolver(s.network, C, Xi=0.1, width="fixed", resume=True)
        s.evolve(2, 20 * YR)
    return s


print(__doc__)
for f in [float(v) for v in sys.argv[1:]] or [0.5, 1e-3]:
    for rule in ("law", "centers"):
        s = build()
        s._face_rule = rule
        T._set_trib(s.network, f)
        s._take_state()
        sec = s._section(s.h, s.z_f - s.z_t, s.b)
        tau = s.h * 0.005 / (1.65 * 0.03) / C.tau_star_c     # h S / (R D) over critical, at the bed slope
        t = time.time()
        note = "ran"
        log, finish, t_run = [], s._finish_step, [0.0]

        def finished():
            finish()
            H = s.z_f - s.z_t
            j = int(np.argmin(H))
            t_run[0] += s.last_substep_lengths[-1] if len(s.last_substep_lengths) else 0.0
            log.append((len(log) + 1, j, H[j], s.h[j], s.z_t[j]))
        s._finish_step = finished

        def out_of_time(*_):
            raise TimeoutError("over %d s inside the step" % LIMIT)
        signal.signal(signal.SIGALRM, out_of_time)
        signal.alarm(LIMIT)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                s.evolve(1, 20 * YR)
            except Exception as e:                  # noqa: BLE001
                note = type(e).__name__ + ": " + str(e)[:90]
        signal.alarm(0)
        H0 = None
        for k in sorted(set([0, 1, 2, len(log) // 2, len(log) - 2, len(log) - 1])):
            if 0 <= k < len(log):
                print("   accepted part %4d: least bank height at node %2d: H %.4f m, depth %.4f m, "
                      "thalweg %.3f m" % log[k])
        print("f %g, face rule %-7s: %s; parts %s; %.1f s" % (f, rule, note, s.last_substeps, time.time() - t))
        if rule == "law":
            print("   before the step: h S/(R D) over critical  " + " ".join("%.2f" % v for v in tau))
            print("   channel load Qc [m3/s]                    " + " ".join("%.2e" % v for v in sec["Qc"]), flush=True)
