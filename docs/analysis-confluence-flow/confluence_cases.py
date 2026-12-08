"""
Steady flow at a confluence across flow regimes: a Y network, its reference,
and the evolving-channel solver set up on it.

The network (all choices are this harness's, 2026-12-04):
- two tributaries, each 10 km long (x = 0 to 10 km), join a trunk 10 km long
  (x = 10 to 20 km); base level at x = 20 km, thalweg elevation 0 there;
- fixed bed, fixed width (``width="fixed"``), banks 30 m high (in bank), valley
  three times the channel wide (never wetted); GravelClosure(D=0.03), no
  hydraulic radius (depth for radius), g = 9.805, as in
  tests/mixed_regime_cases.py;
- the bed is continuous at the junction: each tributary's thalweg is the
  trunk's at 10 km plus its own fall;
- the solver's nodes are ``dx`` apart from x = 0 to 10 km - dx on each
  tributary and from 10 km to 20 km - dx on the trunk, so the reach from each
  tributary's last node to the trunk's first node (the junction reach) is
  ``dx`` long;
- each reach's regime is set by its bed slope, the slope at which normal flow
  in bank has a given Froude number: "sub" Froude 0.5, "sup" Froude 1.3,
  "ms" Froude 0.5 then 1.3 from the reach's midpoint (mild to steep: through
  critical depth), "sm" Froude 1.3 then 0.5 from the midpoint (steep to mild:
  a jump). The Froude numbers are those of the single-reach suite.

Discharge and width (choices): ratio "1:1": Q = 100 + 100 m3/s, widths 100 and
100 m, trunk 200 m3/s in 200 m (one unit discharge, 1 m2/s, everywhere);
ratio "4:1": Q = 160 + 40 m3/s, widths 100 and 100 m (unit discharges 1.6 and
0.4 m2/s), trunk 200 m3/s in 200 m (1 m2/s). Width set by discharge in the
trunk, so the trunk's regime is the one its slope gives at 1 m2/s.

The reference (``network_reference``) is not an outside model. It is the
HEC-RAS mixed-flow method of tests/mixed_regime_cases.py (standard step on 2-m
nodes, the trapezoid rule for friction; subcritical branch from downstream,
held at critical depth where it has no solution; supercritical branch from
upstream and from every critical control; at each node the branch of greater
specific force), reach by reach, joined at the junction by a stated rule.
"""

import math
import os
import sys
import warnings

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import mixed_regime_cases as C          # noqa: E402  Section, gravel_section, G, D, DEEP

G, D, DEEP = C.G, C.D, C.DEEP
LR = 10000.0                            # length of each reach [m]
XJ = LR                                 # the junction (trunk's first node)
XB = 2.0 * LR                           # base level
FR = {"sub": (0.5, 0.5), "sup": (1.3, 1.3), "ms": (0.5, 1.3), "sm": (1.3, 0.5)}
RATIOS = {"1:1": ((100.0, 100.0), (100.0, 100.0)), "4:1": ((160.0, 40.0), (100.0, 100.0))}
BM = 200.0                              # trunk width [m]


def hn_of(Fr, q):
    return (q * q / (G * Fr * Fr)) ** (1.0 / 3.0)


class Reach:
    """One reach from ``x0`` to ``x0 + LR``: bed slope by Froude number from a
    regime of ``FR``, discharge ``Q``, width ``b``."""

    def __init__(self, regime, Q, b, x0, sec):
        self.regime, self.Q, self.b, self.x0 = regime, float(Q), float(b), float(x0)
        Fa, Fb = FR[regime]
        self.Sa = C.slope_for_froude(Fa, b, Q, sec)
        self.Sb = C.slope_for_froude(Fb, b, Q, sec)
        self.xmid = x0 + 0.5 * LR

    def S0(self, x):
        return np.where(np.asarray(x) < self.xmid, self.Sa, self.Sb)

    def fall(self, x):
        """Fall of the thalweg from x to the reach's lower end."""
        x = np.asarray(x, float)
        xe = self.x0 + LR
        return np.where(x < self.xmid, self.Sa * (self.xmid - x) + self.Sb * (xe - self.xmid),
                        self.Sb * (xe - x))

    def breaks(self):
        return [self.xmid] if self.Sa != self.Sb else []


class NetCase:
    """A Y network: tributaries ``r1``, ``r2`` into trunk ``rm`` (regimes of
    ``FR``), discharge ratio ``ratio`` (a key of ``RATIOS``)."""

    def __init__(self, r1, r2, rm, ratio="1:1", sec=None, Qb=None):
        sec = sec or C.gravel_section()
        (Q1, Q2), (b1, b2) = RATIOS[ratio] if Qb is None else Qb
        self.name = "%s+%s>%s_%s" % (r1, r2, rm, ratio)
        self.ratio = ratio
        self.trunk = Reach(rm, Q1 + Q2, BM if Qb is None else b1 + b2, XJ, sec)
        self.tribs = [Reach(r1, Q1, b1, 0.0, sec), Reach(r2, Q2, b2, 0.0, sec)]
        self.z_junction = float(self.trunk.fall(XJ))

    def zt(self, k, x):
        """Thalweg of reach k (0, 1 tributaries; 2 trunk) at x."""
        if k == 2:
            return self.trunk.fall(x)
        return self.z_junction + self.tribs[k].fall(x)

    def reach(self, k):
        return self.tribs[k] if k < 2 else self.trunk

    def marks(self, k):
        """Places a far node must keep away from in reach k: the junction and
        the reach's slope break (jumps of the reference are added by the
        caller)."""
        return [XJ] + self.reach(k).breaks()


# ---------------------------------------------------------------- reference

class _Arrays:
    """Section functions of one reach on reference nodes."""

    def __init__(self, nc, k, x, sec):
        r = nc.reach(k)
        self.x, self.z, self.S0 = x, nc.zt(k, x), r.S0(x)
        self.Q, self.b, self.sec = r.Q, r.b, sec
        self.hc = (self.Q / self.b) ** (2.0 / 3.0) / G ** (1.0 / 3.0)   # in bank, alpha = 1
        self.n = x.size

    def E(self, h): return self.sec.E(h, DEEP, self.b, 3.0 * self.b, self.Q)
    def Sf(self, h): return self.sec.S(h, DEEP, self.b, 3.0 * self.b, self.Q)
    def M(self, h): return self.sec.M(h, DEEP, self.b, 3.0 * self.b, self.Q)

    def normal(self, j):
        return brentq(lambda h: self.Sf(h) - self.S0[j], 1e-4, 60.0, xtol=1e-13)


def _sub_march(a, sub, dxr):
    """Subcritical branch upstream from sub[-1] (held at critical depth where
    the step has no subcritical solution)."""
    for j in range(a.n - 2, -1, -1):
        rhs = a.z[j + 1] + a.E(sub[j + 1]) + 0.5 * a.Sf(sub[j + 1]) * dxr
        f = lambda h: a.z[j] + a.E(h) - 0.5 * a.Sf(h) * dxr - rhs
        sub[j] = brentq(f, a.hc, 60.0, xtol=1e-13) if f(a.hc) < 0 else a.hc


def _sup_march(a, sup, control, dxr):
    """Supercritical branch downstream from where sup is set and from every
    critical control."""
    for j in range(a.n - 1):
        if np.isnan(sup[j]):
            if control[j]:
                sup[j] = a.hc
            else:
                continue
        rhs = a.z[j] + a.E(sup[j]) - 0.5 * a.Sf(sup[j]) * dxr
        f = lambda h: a.z[j + 1] + a.E(h) + 0.5 * a.Sf(h) * dxr - rhs
        ok = f(a.hc) < 0 and f(1e-4) > 0
        sup[j + 1] = brentq(f, 1e-4, a.hc, xtol=1e-13) if ok else a.hc


def _pick(a, sub, sup):
    h = sub.copy()
    for j in range(a.n):
        if not np.isnan(sup[j]) and a.M(sup[j]) > a.M(sub[j]):
            h[j] = sup[j]
    return h


def _trib_from_trunk(t, m, hm, rule, dxr, others=None):
    """Depth at a tributary's last node (x = 10 km - dxr) on its subcritical
    branch, from the trunk's first node at depth ``hm``.
    rule "energy" (the solver's): a standard step over the junction reach from
    the trunk's section (trunk discharge and width) to the tributary's.
    rule "stage": equal water surface at the junction (the tributary's section
    at x = 10 km has the trunk's depth), then a step in the tributary.
    rule "momentum": both tributaries at one depth at x = 10 km, with
    sum of their specific forces = the trunk's (no angle, no friction or weight
    over the coincident point), then a step in the tributary."""
    j = t.n - 1
    if rule == "energy":
        rhs = m.z[0] + m.E(hm) + 0.5 * m.Sf(hm) * dxr
        f = lambda h: t.z[j] + t.E(h) - 0.5 * t.Sf(h) * dxr - rhs
        return brentq(f, t.hc, 60.0, xtol=1e-13) if f(t.hc) < 0 else t.hc
    if rule == "stage":
        hj = hm
    elif rule == "momentum":
        Mm = m.M(hm)
        fm = lambda h: sum(o.M(h) for o in others) - Mm
        hcmax = max(o.hc for o in others)
        hj = brentq(fm, hcmax, 60.0, xtol=1e-13) if fm(hcmax) < 0 else hcmax
    else:
        raise ValueError(rule)
    hj = max(hj, t.hc)
    zj = m.z[0]
    rhs = zj + t.E(hj) + 0.5 * t.Sf(hj) * dxr
    f = lambda h: t.z[j] + t.E(h) - 0.5 * t.Sf(h) * dxr - rhs
    return brentq(f, t.hc, 60.0, xtol=1e-13) if f(t.hc) < 0 else t.hc


def network_reference(nc, dxr=2.0, rule="energy"):
    """Mixed-regime profile of the Y network ``nc`` on nodes ``dxr`` apart.

    Junction rule ("energy", the solver's condition; see ``_trib_from_trunk``
    for "stage" and "momentum", used only for comparison):
    1. Trunk: subcritical branch from base level (normal depth there, or
       critical depth if that is lower) to its first node (x = 10 km).
    2. Each tributary: subcritical branch from the trunk's first node, by the
       rule, then upstream.
    3. Each tributary: supercritical branch from its head (normal depth if
       that is supercritical) and from its critical controls; pick per node.
    4. Trunk's first node, supercritical branch: started where at least one
       tributary arrives supercritical (its picked state at its last node):
       the depth below critical whose energy level, stepped from the
       tributaries (trapezoid rule over the junction reach), is the
       discharge-weighted mean of the tributaries' (conservation of the flux
       of energy; for "momentum", whose specific force is the sum of theirs);
       kept only where its specific force exceeds that of the trunk's
       subcritical branch there (else a jump at the junction). Where the
       trunk's subcritical branch is held at critical depth at its first node
       (a control) and no tributary arrives supercritical, it starts at
       critical depth.
    5. Trunk: supercritical branch downstream; pick per node.
    Returns per reach k: x, h, hc, jumps; and a flag per tributary of whether
    it arrives supercritical."""
    sec = C.gravel_section()
    xt = np.arange(0.0, LR - 0.5 * dxr, dxr)
    xm = np.arange(XJ, XB + 0.5 * dxr, dxr)
    T = [_Arrays(nc, k, xt, sec) for k in (0, 1)]
    m = _Arrays(nc, 2, xm, sec)
    # 1. trunk subcritical
    subm = np.full(m.n, np.nan)
    subm[-1] = max(m.normal(m.n - 1), m.hc)
    _sub_march(m, subm, dxr)
    # 2.-3. tributaries
    hs, arrive = [], []
    for t in T:
        sub, sup = np.full(t.n, np.nan), np.full(t.n, np.nan)
        sub[-1] = _trib_from_trunk(t, m, subm[0], rule, dxr, others=T)
        _sub_march(t, sub, dxr)
        control = np.isclose(sub, t.hc, rtol=0, atol=1e-10)
        h_in = t.normal(0)
        if h_in < t.hc:
            sup[0] = h_in
        _sup_march(t, sup, control, dxr)
        h = _pick(t, sub, sup)
        hs.append(h)
        arrive.append(bool(h[-1] < t.hc - 1e-9))
    # 4. trunk head, supercritical
    supm = np.full(m.n, np.nan)
    ctrl_m = np.isclose(subm, m.hc, rtol=0, atol=1e-10)
    if any(arrive):
        if rule == "momentum":
            target = sum(T[k].M(hs[k][-1]) for k in (0, 1))
            f = lambda h: m.M(h) - target
            ok = f(1e-4) > 0 and f(m.hc) < 0
            cand = brentq(f, 1e-4, m.hc, xtol=1e-13) if ok else m.hc
        else:
            Qm = m.Q
            target = sum(T[k].Q / Qm * (T[k].z[-1] + T[k].E(hs[k][-1]) - 0.5 * T[k].Sf(hs[k][-1]) * dxr)
                         for k in (0, 1))
            f = lambda h: m.z[0] + m.E(h) + 0.5 * m.Sf(h) * dxr - target
            ok = f(m.hc) < 0 and f(1e-4) > 0
            cand = brentq(f, 1e-4, m.hc, xtol=1e-13) if ok else m.hc
        if m.M(cand) > m.M(subm[0]):
            supm[0] = cand
    elif ctrl_m[0]:
        supm[0] = m.hc
    if np.isnan(supm[0]):
        ctrl_m[0] = False
    _sup_march(m, supm, ctrl_m, dxr)
    hm = _pick(m, subm, supm)
    out = {}
    for k, (a, h) in enumerate(zip(T + [m], hs + [hm])):
        fast = h < a.hc - 1e-9
        jumps = a.x[1:][fast[:-1] & ~fast[1:]]
        out[k] = dict(x=a.x, h=h, hc=np.full(a.n, a.hc), jumps=jumps)
    out["arrive"] = arrive
    return out


def flat_reference(nc, dxr=2.0, rule="energy"):
    """network_reference as flat arrays, for saving."""
    r = network_reference(nc, dxr, rule)
    d = {}
    for k in (0, 1, 2):
        for key in ("x", "h", "jumps"):
            d["%d_%s" % (k, key)] = r[k][key]
    d["arrive"] = np.array(r["arrive"])
    return d


REF_DIR = os.path.join(HERE, "refs")


def provenance():
    """The commit of the worktree and the SHA-1 of the solver's source as
    read now (the solver was changed by another session during this work)."""
    import hashlib
    import subprocess
    root = os.path.join(HERE, "..", "..")
    head = subprocess.run(["git", "-C", root, "rev-parse", "--short", "HEAD"],
                          capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", root, "status", "--porcelain", "src"],
                           capture_output=True, text=True).stdout.strip()
    with open(os.path.join(root, "src", "fluvtree", "solvers", "evolving_channel.py"), "rb") as f:
        sha = hashlib.sha1(f.read()).hexdigest()[:12]
    return "worktree HEAD %s, src %s, evolving_channel.py sha1 %s" % (
        head, "modified" if dirty else "clean", sha)


def cached_reference(nc, rule="energy", dxr=2.0):
    os.makedirs(REF_DIR, exist_ok=True)
    fn = os.path.join(REF_DIR, "%s__%s__%g.npz" % (nc.name.replace(">", "-").replace(":", "x")
                                                   .replace("+", "p"), rule, dxr))
    if not os.path.exists(fn):
        np.savez(fn, **flat_reference(nc, dxr, rule))
    with np.load(fn) as f:
        return {k: f[k] for k in f.files}


# ---------------------------------------------------------------- solver

def solver(nc, dx):
    """The evolving-channel solver, width held, on the Y network ``nc`` with
    nodes ``dx`` apart; returns the solver and each segment's node x."""
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.processes import build_network
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    xt = np.arange(0.0, LR - 0.5 * dx, dx)
    xm = np.arange(XJ, XB - 0.5 * dx, dx)
    xs = [xt, xt.copy(), xm]
    zts = [nc.zt(k, xs[k]) for k in range(3)]
    Q = [np.full(xs[k].size, nc.reach(k).Q) for k in range(3)]
    b = [np.full(xs[k].size, nc.reach(k).b) for k in range(3)]
    nw = build_network([[], [], [0, 1]], [[2], [2], []], x=[v.copy() for v in xs],
                       z=[zts[k] + DEEP for k in range(3)], Q=Q,
                       B=[3.0 * v for v in b], S0=float(nc.trunk.Sb), x_bl=XB, z_bl=DEEP,
                       Q_s_0=1.0)
    for k in range(3):
        nw.set_segment_field(k, "b_engineered", b[k])
        nw.set_segment_field(k, "thalweg", zts[k])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, GravelClosure(D=D), Xi=0.1, width="fixed", g=G,
                                  water_level="normal")
    return s, xs


OPTIONS = {"floor+fit": dict(_energy_floor=0.1, _friction_fit=10.0 / 3.0, _outlet_fit=True),
           "defaults": dict(_energy_floor=None, _friction_fit=None, _outlet_fit=False)}


def solve(s, opts, max_iter=200):
    """Flow-only solve from the solver's start (normal depth at the local bed
    slope) and from 1.3 times it, as tests/test_fixed_channel_flow.py."""
    for k, v in opts.items():
        setattr(s, k, v)
    start, out = s.h.copy(), []
    for factor in (1.0, 1.3):
        s.h = factor * start
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=max_iter))
    s.h = start
    return out


def score(nc, dx, opts, ref=None):
    """Per reach: converged from each start, largest |hA - hB| [m], largest
    relative depth error over all nodes and over far nodes (more than 500 m
    from the junction, the reach's slope break and every jump of the
    reference in that reach). Error read from start A."""
    ref = ref or cached_reference(nc)
    s, xs = solver(nc, dx)
    (ha, oka), (hb, okb) = solve(s, opts)
    rows, off = [], 0
    for k in range(3):
        n = xs[k].size
        sl = slice(off, off + n)
        off += n
        xr, hr = ref["%d_x" % k], ref["%d_h" % k]
        idx = np.searchsorted(xr, xs[k] - 1e-6)
        assert np.allclose(xr[idx], xs[k])
        h_ref = hr[idx]
        err = np.abs(ha[sl] - h_ref) / h_ref
        far = np.ones(n, bool)
        for xm in nc.marks(k) + list(ref["%d_jumps" % k]):
            far &= np.abs(xs[k] - xm) > 500.0
        rows.append(dict(reach=k, okA=bool(oka), okB=bool(okb),
                         dAB=float(np.max(np.abs(ha[sl] - hb[sl]))),
                         err_all=float(err.max()), err_far=float(err[far].max()) if far.any() else np.nan,
                         where_all=float(xs[k][np.argmax(err)]), nfar=int(far.sum())))
    return rows, (ha, hb, xs, s)
