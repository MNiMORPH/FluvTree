"""
In evolve (width mode "dynamic"; no fitted weight, evolve's default and what two
flows are written for), three ways: the divided channel with its floor (mu 0.1),
two flows without a floor, two flows with the floor per part (mu 0.1). Cases:

- step5: the fifth step after a discharge cut (docs/analysis-small-discharge/
  step5_diag.py; network of zero_discharge_check.py, gravel, Xi 0.1; two steps of
  20 yr, then tributary 1 at f = 1e-3 of its discharge and five steps of 20 yr);
- cobble: the aggrading cobble case (docs/analysis-floor-mobile-bed/agg_diag.py:
  cobble D 300 mm, Q 1,000 m3/s, S 0.04, supply 1.25 times the head's own load,
  1,000-m nodes, Xi 0.1 (the case's; env XI not set), the avulsion reset off
  (RESET not set); steps of 1 yr, 6 of them);
- beaver: the Beaver Y (docs/analysis-two-flow/whitewater_y.py beaver; steps of
  1 yr, 10 of them).

Per step: parts, failed solves (Newton's iterations that did not converge, by a
wrapper of ``_newton`` as agg_diag.py counts them), seconds, channels born and
erased, supercritical cells (each part's own Froude number) at the end, and over
the banks; and how the run ends. Rows are appended to evolve_<case>.out as they
come.
Run: PYTHONPATH=../../src:../../tests:../analysis-small-discharge:../analysis-floor-mobile-bed:../analysis-two-flow \
     python evolve_cases.py <step5|cobble|beaver> [variants, comma separated]
"""
import os
import sys
import time
import warnings

import numpy as np

warnings.simplefilter("ignore")

case = sys.argv[1]
VARIANTS = {"divided_floor": ("divided", 0.1), "two_nofloor": ("two", None), "two_floor": ("two", 0.1)}
want = sys.argv[2].split(",") if len(sys.argv) > 2 else list(VARIANTS)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evolve_%s.out" % case)


def say(line):
    print(line, flush=True)
    with open(OUT, "a") as f:
        f.write(line + "\n")


def build(parts, floor):
    if case == "step5":
        import zero_discharge_check as Z
        from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
        net = Z.network()
        s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, flow_parts=parts, stability_floor=floor)
        return net, s
    if case == "cobble":
        import steep_cases as SC
        s, x = SC.make("dynamic", "uniform", 1000.0, 10000.0, supply=1.25, flow_parts=parts,
                       stability_floor=floor)
        return None, s
    import beaver_y as BY
    net, s = BY.build(parts)
    s._energy_floor = floor
    return net, s


def steps():
    """(label, dt, before) of each step; ``before`` acts on the network first."""
    if case == "step5":
        import zero_discharge_check as Z
        out = [("before the cut %d" % (k + 1), Z.DT, None) for k in range(2)]
        out += [("after the cut %d" % (k + 1), Z.DT, (lambda net: Z.set_trib(net, 1e-3)) if k == 0 else None)
                for k in range(5)]
        return out
    YR = 3.15576e7
    return [("t %d yr" % (k + 1), YR, None) for k in range(6 if case == "cobble" else 10)]


say("=" * 100)
say(__doc__.strip().splitlines()[0] + " (%s; %s)" % (case, time.strftime("%Y-%m-%d %H:%M")))
for label in want:
    parts, floor = VARIANTS[label]
    net, s = build(parts, floor)
    fails = [0]
    newton = s._newton

    def counted(*a, _n=newton):
        out = _n(*a)
        fails[0] += int(not out[4])
        return out
    s._newton = counted
    say("%s: flow_parts=%r, stability_floor=%r" % (label, parts, floor))
    t0 = time.time()
    end = "all steps done"
    for name, dt, before in steps():
        if before is not None:
            before(net)
        fails[0] = 0
        t = time.time()
        try:
            s.evolve(1, dt)
        except Exception as e:
            end = "FAILED at %s: %s: %s" % (name, type(e).__name__, str(e)[:220])
            say("  %-16s failed solves %d in it, %.1f s; %s" % (name, fails[0], time.time() - t, end))
            break
        sig = s._sig if parts == "two" else None
        H = s.z_f - s.z_t
        say("  %-16s parts %3d  failed solves %3d  %7.1f s  born %d erased %d  supercritical %d  over the banks %d" % (
            name, s.last_substeps, fails[0], time.time() - t, s.last_births, s.last_erased,
            int(s._supercritical(None, sig).sum()), int((s.h > H).sum())))
    say("  %s: %s; total %.1f s" % (label, end, time.time() - t0))
