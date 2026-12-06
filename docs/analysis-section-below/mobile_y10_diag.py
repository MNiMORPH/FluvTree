"""
The mobile gravel Y on 10-m nodes that did not advance (mobile_y10_probe.py:
confluence_cases.py's sub+sub>sup 4:1 with reaches 1 km long, 300 nodes, the
width held, the harness's supply at each head, floor + fit): the state it
starts in, and how one step of ``yr`` years ends under a limit of 60 s.
Printed: the supply at the heads against the load that the head nodes'
sections carry at the start [m3/s]; per segment at the start the least and
greatest bank height [m], depth [m], channel load [m3/s] and Froude number
(mean velocity of the channel over sqrt(g h)); how the step ended; and at the
end the node of least bank height.
Run: PYTHONPATH=src:tests python docs/analysis-section-below/mobile_y10_diag.py [yr] [level|energy]
"""
import os, signal, sys, time, warnings
import numpy as np
sys.path.insert(0, os.path.join(os.getcwd(), "docs", "analysis-junction-level"))
import level_cases as LC
LC.N.LR, LC.N.XJ, LC.N.XB = 1000.0, 1000.0, 2000.0
nc = LC.N.NetCase("sub", "sub", "sup", "4:1")
yr = float(sys.argv[1]) if len(sys.argv) > 1 else 0.001
rule = sys.argv[2] if len(sys.argv) > 2 else "energy"
s, xs = LC.solver(nc, 10.0, rule)
s._energy_floor, s._friction_fit = 0.1, 10.0 / 3.0
warnings.simplefilter("ignore")
YR = 365.25 * 86400.0
print(__doc__)
print("nodes %d, width mode %s, junction %s, step %g yr" % (s._n, s.width, rule, yr))
H = s.z_f - s.z_t
sec = s._section(s.h, H, s.b)
sup = np.atleast_1d(s.boundary_fluxes()[0])
heads = [int(s._starts[k]) for k in range(len(s._segs)) if k < 2]
print("supply at the heads (sum) %s m3/s; load of the head nodes' own sections: %s m3/s" % (
    sup, [float(sec["Qc"][j] + sec["Qf"][j]) for j in heads]))
Q = s._Qn
for si in range(len(s._segs)):
    sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
    Fr = Q[sl] / (s.b[sl] * s.h[sl]) / np.sqrt(9.81 * s.h[sl])
    print("segment %d: Q %g, b %.1f..%.1f, H %.3f..%.3f, h %.3f..%.3f, Qc %.3e..%.3e, Fr(channel, as if all in bank) %.2f..%.2f"
          % (si, Q[sl][0], s.b[sl].min(), s.b[sl].max(), H[sl].min(), H[sl].max(), s.h[sl].min(), s.h[sl].max(),
             sec["Qc"][sl].min(), sec["Qc"][sl].max(), Fr.min(), Fr.max()))


def out_of_time(*_):
    raise TimeoutError("over 60 s inside the step")


signal.signal(signal.SIGALRM, out_of_time)
signal.alarm(60)
t0, note = time.time(), "ran"
try:
    s.evolve(1, yr * YR)
except Exception as e:                              # noqa: BLE001
    note = type(e).__name__ + ": " + str(e)[:400]
signal.alarm(0)
H = s.z_f - s.z_t
j = int(np.argmin(H))
print("step: %s; parts %s; %.0f s" % (note, s.last_substeps, time.time() - t0))
print("least bank height at node %d: H %.4f m, depth %.4f m" % (j, H[j], s.h[j]))
