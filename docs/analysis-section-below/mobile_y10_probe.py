"""
Probe of a mobile bed on the gravel Y of the confluence suite on 10-m nodes (confluence_cases.py,
sub+sub>sup 4:1, with reaches 1 km long, 300 nodes, width held, the harness's supply of 1 m3/s at
each head, floor + fit; the case on which the level rule's coupled system was refused before the
energy refusal was removed): one step of 0.001 yr, the
calls of `_system` counted and printed every 20 with the time. Run from the root of a tree, with the
junction rule as the second argument (default "level"); stopped by `timeout 100`.

Run: timeout 100 env PYTHONPATH=src:tests python docs/analysis-section-below/mobile_y10_probe.py 0.001 [level|energy]
"""
import os, sys, time, warnings
sys.path.insert(0, os.path.join(os.getcwd(), "docs", "analysis-junction-level"))
import level_cases as LC
LC.N.LR, LC.N.XJ, LC.N.XB = 1000.0, 1000.0, 2000.0
nc = LC.N.NetCase("sub", "sub", "sup", "4:1")
s, xs = LC.solver(nc, 10.0, sys.argv[2] if len(sys.argv) > 2 else "level")
s._energy_floor, s._friction_fit = 0.1, 10.0 / 3.0
warnings.simplefilter("ignore")
YR = 365.25 * 86400.0
c = {"n": 0}
real = s._system
def w(*a, **k):
    c["n"] += 1
    if c["n"] % 20 == 0: print("calls", c["n"], "%.0f s" % (time.time() - t0), flush=True)
    return real(*a, **k)
s._system = w
t0 = time.time()
print("nodes", s._n, flush=True)
s.evolve(1, float(sys.argv[1]) * YR)
print("one step", sys.argv[1], "yr:", s.last_substeps, "parts,", c["n"], "calls of _system, %.0f s" % (time.time() - t0), flush=True)
