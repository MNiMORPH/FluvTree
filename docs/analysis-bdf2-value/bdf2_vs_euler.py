"""Is BDF2 worth having? Second-order BDF2 (the solvers' default) against first-order backward Euler
(the same solver with its history dropped before every step, `restart_history()`), on a five-river
network (rivers 1 + 2 -> 3, 3 + 4 -> 5; each 10 km, 40 nodes; discharge 100, 100, 200, 100, 300 m^3/s;
1 km valleys):

  gravel       GravelBed; head supplies stepped to 1, 2 and 3 times river 1's capacity; to T = 200 yr
  sand         SandBed; the same supply step; to T = 100 yr
  gravel_rock  GravelBed over erodible rock (2 m of gravel, K = 2e-9, m = 0.5, H = 0.5 m); base level
               falls 20 m at t = 0; to T = 2000 yr

Each is run to T in N equal steps (no step control), N = 8 ... 256, with both schemes, and compared
with a BDF2 reference of 4096 steps: RMS and largest difference of bed elevation over all nodes.
The Newton linear solves are counted as the cost. Run:  python bdf2_vs_euler.py"""
import os, sys, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from fluvtree.processes import build_network, GravelBed, SandBed
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure
import fluvtree.solvers.engine as _engine

SOLVES = [0]
_spsolve = _engine.spsolve
def _count(*a, **k):
    SOLVES[0] += 1
    return _spsolve(*a, **k)
_engine.spsolve = _count

YR, N, L = 3.15576e7, 40, 10.0e3
DX = L / N
UP, DOWN = [[], [], [0, 1], [], [2, 3]], [[2], [2], [4], [4], []]
X_HEAD, X_BL = [0.0, 0.0, L, L, 2 * L], 3 * L
Q = [100.0, 100.0, 200.0, 100.0, 300.0]
SUPPLY = {0: 1.0, 1: 2.0, 3: 3.0}
SAND = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
CASES = {"gravel": (1e-3, 0.0, 200.0), "sand": (1e-4, 0.0, 100.0), "gravel_rock": (1e-3, -20.0, 2000.0)}

def make(case):
    slope, z_bl, T = CASES[case]
    x = [X_HEAD[s] + DX * np.arange(N) for s in range(5)]
    rn = build_network(UP, DOWN, x=x, z=[slope * (X_BL - xi) for xi in x], Q=[np.full(N, q) for q in Q],
                       B=[np.full(N, 1000.0) for _ in range(5)], x_bl=X_BL, z_bl=z_bl, Q_s_0=0.0)
    closure = SandClosure(**SAND) if case == "sand" else GravelClosure(D=0.005)
    q1 = float(closure.sediment_discharge(Q[0], slope))
    for s, f in SUPPLY.items():
        rn.set_Q_s_0(f * q1, head=s)
    if case == "sand":
        return rn, SandBed(rn, valley_confined=True, step_control=False, **SAND), T
    if case == "gravel":
        return rn, GravelBed(rn, D=0.005, valley_confined=True, step_control=False), T
    for s in range(5):
        rn.set_segment_field(s, "z_floor", rn.get_segment_field(s, "z") - 2.0)
    return rn, GravelBed(rn, D=0.005, valley_confined=True, rock_K=2e-9, rock_m=0.5, floor_scale=0.5,
                         step_control=False), T

def run(case, nsteps, euler):
    rn, p, T = make(case)
    SOLVES[0] = 0
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        for _ in range(nsteps):
            if euler:
                p.restart_history()
            p.step(dt=T / nsteps * YR, nt=1)
    z = np.concatenate([rn.get_segment_field(s, "z") for s in range(5)])
    return z, SOLVES[0], sum("converge" in str(x.message).lower() for x in w)

if __name__ == "__main__":
    for case in CASES:
        T = CASES[case][2]
        zref, _, nc = run(case, 4096, euler=False)
        print("%s: T = %g yr; reference BDF2, 4096 steps (%d convergence warnings)" % (case, T, nc), flush=True)
        print("  steps   dt [yr]   BDF2 rms [m]  max [m]  solves |  Euler rms [m]  max [m]  solves | Euler/BDF2 rms")
        E = {False: [], True: []}; dts = []
        for n in (8, 16, 32, 64, 128, 256):
            row = {}
            for euler in (False, True):
                z, solves, nc = run(case, n, euler)
                d = z - zref
                row[euler] = (np.sqrt(np.mean(d ** 2)), np.max(np.abs(d)), solves, nc)
                E[euler].append(row[euler][0])
            dts.append(T / n)
            print("  %5d  %8.3f   %.3e    %.3e  %5d%s |  %.3e     %.3e  %5d%s | %6.1f" % (
                n, T / n, row[False][0], row[False][1], row[False][2], "*" if row[False][3] else " ",
                row[True][0], row[True][1], row[True][2], "*" if row[True][3] else " ",
                row[True][0] / row[False][0]), flush=True)
        for euler, name in ((False, "BDF2"), (True, "Euler")):
            o = np.polyfit(np.log(dts), np.log(E[euler]), 1)[0]
            o2 = np.polyfit(np.log(dts[-3:]), np.log(E[euler][-3:]), 1)[0]
            print("  %s: error ~ dt^%.2f over all steps, dt^%.2f over the three smallest (* = a step did not converge)"
                  % (name, o, o2))
