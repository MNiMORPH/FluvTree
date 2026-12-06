"""
A mobile gravel confluence at a held width (width="fixed"): two tributaries
joining a trunk, every bed moving at the start, each head supplied the load
that its own channel carries at the start, normal flow at base level.

Network (choices of this script, each a proposal): GravelClosure(D=0.03)
with its defaults (Wong and Parker, tau*_c 0.0495, epsilon 0.2); Xi 0.1;
one slope S = 0.005 on all three reaches; valley width 500 m; tributaries
2 km long (nodes at 0, dx, ..., 2000 - dx), trunk 2 km (nodes from the
junction at x = 2000 m down to 4000 - dx), base level at 4000 m with normal
flow. Trunk 200 m3/s; tributaries 100 + 100 m3/s ("1:1") or 40 + 160 m3/s
("4:1", tributary 1 the larger). The width is the width law's own balance on
the initial bed (the dynamic solver's start, k_w = 4.880e-4, as in
tests/test_held_channel_fills.py), then held (b_engineered, resume=True). The
supply at each head, Q_s_0, is the load (channel plus floodplain) of that
head node's own section at the start.

Runs, each of 1-yr steps under a hard limit of 120 s (signal.alarm):
  eq       5 steps, nothing changed
  sup+10   10 steps, tributary 1's supply x 1.1
  sup-10   10 steps, tributary 1's supply x 0.9
  sup x2   10 steps, tributary 1's supply x 2
  Qcut     10 steps, tributary 1's discharge cut so that the trunk carries
           0.6 of its discharge (1:1: x 0.2; 4:1: x 0.5); the trunk's
           discharge is the sum. A channel set up at 1.2 tau*_c at a held
           width and slope is at tau*_c at 0.738 of its discharge
           (docs/analysis-small-discharge/held/threshold_arithmetic.txt).

Printed per run: steps done; parts (sum over the steps); failed solves
(solves that did not converge and were followed by a shorter part, counted
by wrapping the solver's _newton, as in docs/analysis-small-discharge/
parts_table.py); how it ended; the largest |change of thalweg| over all nodes
since the start of the run [m]; the least bank height (z_f - z_t) [m] with
its segment and x; the sediment budget: change of stored_volume() [m3]
against the sum over steps of (supply - outflow) dt, the fluxes of
boundary_fluxes() taken as the mean of their values at the start and end of
each step (trapezoid in time, an estimate); and the change of thalweg [m] at
the node nearest x = 1500 and 1900 m on tributary 1 and 2100 m on the trunk.

Run from the worktree root:
  PYTHONPATH=src python docs/analysis-mobile-confluence-held/mobile_confluence.py RATIO DX RULE OPTS
  RATIO 1:1 | 4:1; DX meters; RULE energy | level; OPTS defaults | floor+fit
  (floor+fit: stability_floor=0.1, friction_fit=10/3)
A line starting "ROW " per run holds the same numbers as JSON.
"""
import json
import signal
import sys
import time
import warnings

import numpy as np

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

YR = 3.15576e7
S = 0.005
LT = LM = 2000.0
BV = 500.0
QM = 200.0
GRAVEL = GravelClosure(D=0.03)
LIMIT = 120
SPLITS = {"1:1": (100.0, 100.0), "4:1": (40.0, 160.0)}
CUT = {"1:1": 0.2, "4:1": 0.5}
PROBES = ((1, 1500.0), (1, 1900.0), (2, 2100.0))


def network(ratio, dx):
    q0, q1 = SPLITS[ratio]
    xt = np.arange(0.0, LT - 0.5 * dx, dx)
    xm = LT + np.arange(0.0, LM - 0.5 * dx, dx)
    xbl = LT + LM
    zm = S * (xbl - xm)
    zt = zm[0] + S * (xm[0] - xt)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xt.copy(), xt.copy(), xm.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()],
                         Q=[np.full(xt.size, q0), np.full(xt.size, q1), np.full(xm.size, q0 + q1)],
                         B=[np.full(xt.size, BV)] * 3, S0=S, x_bl=xbl, z_bl=0.0,
                         water_surface_bl="normal")


def held(ratio, dx, rule, opts):
    kw = dict(stability_floor=0.1, friction_fit=10.0 / 3.0) if opts == "floor+fit" else {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(network(ratio, dx), GRAVEL, Xi=0.1, k_w=4.880e-4)
        for si, seg in enumerate(s._segs):
            sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
            s.network.set_segment_field(seg, "b_engineered", s.b[sl].copy())
        s = EvolvingChannelSolver(s.network, GRAVEL, Xi=0.1, width="fixed", resume=True,
                                  junction=rule, **kw)
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    supply = {}
    for si, seg in enumerate(s._segs[:2]):
        j = int(s._starts[si])
        supply[seg] = float(sec["Qc"][j] + sec["Qf"][j])
        s.network.set_Q_s_0(supply[seg], head=seg)
    return s, supply


def where(s, j):
    si = int(np.searchsorted(s._starts, j, side="right") - 1)
    x = s.network.get_segment_field(s._segs[si], "x")
    return si, float(x[j - s._starts[si]])


def probe_nodes(s):
    out = []
    for si, x0 in PROBES:
        x = np.asarray(s.network.get_segment_field(s._segs[si], "x"), float)
        k = int(np.argmin(np.abs(x - x0)))
        out.append((int(s._starts[si]) + k, float(x[k])))
    return out


def start_state(s):
    H = s.z_f - s.z_t
    sec = s._section(s.h, H, s.b)
    Fr = s._Qn / (s.b * s.h) / np.sqrt(9.805 * s.h)
    ratio = s.h * sec["S"] / (GRAVEL.R * GRAVEL.D) / GRAVEL.tau_star_c
    return dict(nodes=int(s._n), Fr_max=float(Fr.max()), shields_ratio_min=float(ratio.min()),
                shields_ratio_max=float(ratio.max()), H_min=float(H.min()),
                b=[float(s.b[s._starts[k]]) for k in range(3)],
                Qc=[float(sec["Qc"][s._starts[k]]) for k in range(3)],
                overbank=int(np.sum(sec["y"] > 0)))


def out_of_time(*_):
    raise TimeoutError("time limit of %d s" % LIMIT)


def run(ratio, dx, rule, opts, name):
    s, supply = held(ratio, dx, rule, opts)
    st = start_state(s)
    seg1 = s._segs[1]
    q0, q1 = SPLITS[ratio]
    nt = 5 if name == "eq" else 10
    if name in ("sup+10", "sup-10", "supx2"):
        s.network.set_Q_s_0(supply[seg1] * {"sup+10": 1.1, "sup-10": 0.9, "supx2": 2.0}[name], head=seg1)
    elif name == "Qcut":
        f = CUT[ratio]
        n1 = s._lengths[1]
        s.network.set_segment_field(seg1, "Q", np.full(n1, f * q1))
        s.network.set_segment_field(s._segs[2], "Q", np.full(s._lengths[2], q0 + f * q1))
    tally = dict(fail=0)
    newton = s._newton

    def counted(dt, tol, max_iter):
        out = newton(dt, tol, max_iter)
        tally["fail"] += 0 if out[4] else 1
        return out
    s._newton = counted
    zt0 = s.z_t.copy()
    V0 = s.stored_volume()
    probes = probe_nodes(s)
    steps, parts, net, ending = 0, 0, 0.0, "ran"
    signal.signal(signal.SIGALRM, out_of_time)
    signal.alarm(LIMIT)
    t0 = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for _ in range(nt):
                fin, fout = s.boundary_fluxes()
                s.evolve(1, YR)
                fin2, fout2 = s.boundary_fluxes()
                net += 0.5 * ((fin - fout) + (fin2 - fout2)) * YR
                steps += 1
                parts += s.last_substeps
    except Exception as e:                                    # noqa: BLE001
        ending = "%s: %s" % (type(e).__name__, str(e)[:300])
        parts += getattr(s, "last_substeps", 0) or 0
    signal.alarm(0)
    H = s.z_f - s.z_t
    j = int(np.argmin(H))
    dz = s.z_t - zt0
    k = int(np.argmax(np.abs(dz)))
    row = dict(ratio=ratio, dx=dx, rule=rule, opts=opts, run=name, steps=steps, of=nt, parts=parts,
               fail=tally["fail"], ending=ending, max_dzt=float(dz[k]), at=where(s, k),
               H_min=float(H[j]), H_min_at=where(s, j), dV=float(s.stored_volume() - V0),
               net_flux_dt=float(net), probes=[(x, float(dz[jj])) for jj, x in probes],
               seconds=round(time.time() - t0, 1), start=st, supply=supply)
    return row


def main():
    ratio, dx, rule, opts = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
    names = sys.argv[5:] or ["eq", "sup+10", "sup-10", "supx2", "Qcut"]
    print("case %s dx %g junction %s options %s; each run under a hard limit of %d s (signal.alarm)"
          % (ratio, dx, rule, opts, LIMIT))
    for name in names:
        r = run(ratio, dx, rule, opts, name)
        if name == names[0]:
            print("start: %s; head supply %s m3/s" % (r["start"], r["supply"]))
        print("%-7s steps %d/%d parts %d fail %d | max dzt %+.4e m at seg %d x %g | H min %.4f m at seg %d "
              "x %g | dV %.4e m3, sum (in-out) dt %.4e m3 | probes %s | %.0f s | %s"
              % (name, r["steps"], r["of"], r["parts"], r["fail"], r["max_dzt"], r["at"][0], r["at"][1],
                 r["H_min"], r["H_min_at"][0], r["H_min_at"][1], r["dV"], r["net_flux_dt"],
                 ", ".join("x %g: %+.4e" % p for p in r["probes"]), r["seconds"], r["ending"]))
        print("ROW " + json.dumps(r))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
