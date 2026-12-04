"""
Steady flow over a fixed bed between fixed banks: the cases of the mixed-regime
suite, a reference solution for each, and the solver set up on each.

One reach 20 km long, described by tables along x (m from the head): the bed
slope, the channel width b, the valley width B, the bank height H (floodplain
above thalweg), the discharge Q; and the water level at base level (the normal
depth of the last reach, or a given depth). Friction: ``GravelClosure(D=0.03)``
in channel and floodplain, the divided channel without interaction; g = 9.805.

The cases (``CASES``) are in groups:

- ``U``: uniform, in bank, at normal-flow Froude numbers from 0.2 to 2;
- ``L``: uniform, in bank, with a water level imposed at base level (backwater,
  drawdown, and a supercritical reach drowned from below);
- ``S``: changes of bed slope, in bank (through critical depth, jumps, changes
  within one regime, and two changes 2 km apart);
- ``W``: the channel width changes along the reach (contraction, expansion, a
  throat that chokes the flow, a width that waves);
- ``F``: flow over the floodplain (uniform; a valley that narrows; banks that
  fall along the reach so that the flow leaves the channel; changes of slope);
- ``Q``: the discharge rises by half at mid-reach.

The reference (``reference``) is not an outside model. It is the method of
HEC-RAS for mixed flow on nodes 2 m apart: the subcritical branch by the
standard step from downstream, held at critical depth where it has no
solution; the supercritical branch by the standard step from upstream and from
every critical control; at each node the branch of the greater specific force.
It uses the section's friction slope and specific energy (all of the velocity
head, with the velocity-distribution coefficient of the divided channel) as
written here in ``Section``, which ``check_section`` compares with the
solver's own; it uses none of the solver's energy equation. Critical depth is
the depth of least specific energy; where the specific energy of a section
with a floodplain has two minima the lower of the two is taken and the case's
reference says so (``two_minima``). MASCARET's transcritical kernel agrees with
this method on three of the in-bank cases (docs/analysis-mascaret-transcritical).
"""

import math
import warnings

import numpy as np
from scipy.optimize import brentq, minimize_scalar

LENGTH = 20000.0
G = 9.805
D = 0.03
Q0, B0, VALLEY = 100.0, 100.0, 300.0     # discharge, channel width, valley width
DEEP = 30.0                               # bank height of the in-bank cases


class Section:
    """Friction slope ``S``, specific energy ``E`` and specific force ``M`` of the
    divided section (channel of width b and bank height H in a valley of width
    B), as the evolving-channel solver has them without relief; ``debord``:
    with the Debord formula for the drag between channel and floodplain
    (written out here, not called from the solver). Scalars, for speed."""

    def __init__(self, K, Kfp, use_R, g=G, debord=False):
        self.K, self.Kfp, self.use_R, self.g = float(K), float(Kfp), bool(use_R), float(g)
        self.debord = bool(debord)

    def parts(self, h, H, b, B):
        Hp = max(H, 0.0)
        W, y = B - b, max(h - Hp, 0.0)
        A_c = b * h
        R_c = A_c / (b + 2.0 * min(h, Hp)) if self.use_R else h
        K_c = self.K * A_c * R_c ** (2.0 / 3.0)
        A_f = W * y
        if A_f > 0:
            R_f = A_f / (W + 2.0 * y) if self.use_R else y
            K_f = self.Kfp * A_f * R_f ** (2.0 / 3.0)
            if self.debord:
                A0 = 0.9 * (self.Kfp / self.K) ** (1.0 / 6.0)
                r = R_f / R_c
                A = A0 if r >= 0.3 else 0.5 * (1.0 - A0) * math.cos(math.pi * r / 0.3) + 0.5 * (1.0 + A0)
                K_c, K_f = A * K_c, K_f * math.sqrt(1.0 + A_c / A_f * (1.0 - A * A))
        else:
            K_f = 0.0
        return y, W, A_c, K_c, A_f, K_f

    def S(self, h, H, b, B, Q):
        y, W, A_c, K_c, A_f, K_f = self.parts(h, H, b, B)
        return (Q / (K_c + K_f)) ** 2

    def E(self, h, H, b, B, Q):
        y, W, A_c, K_c, A_f, K_f = self.parts(h, H, b, B)
        Kt, A = K_c + K_f, A_c + A_f
        alpha = (K_c ** 3 / A_c ** 2 + (K_f ** 3 / A_f ** 2 if A_f > 0 else 0.0)) / (Kt ** 3 / A ** 2)
        return h + alpha * (Q / A) ** 2 / (2.0 * self.g)

    def M(self, h, H, b, B, Q):
        y, W, A_c, K_c, A_f, K_f = self.parts(h, H, b, B)
        Kt, A = K_c + K_f, A_c + A_f
        beta = (K_c ** 2 / A_c + (K_f ** 2 / A_f if A_f > 0 else 0.0)) / (Kt ** 2 / A)
        return beta * Q * Q / (self.g * A) + 0.5 * b * h * h + 0.5 * W * y * y


def _table(points):
    """A function of x from breakpoints ((x, value), ...), linear between them."""
    xs, vs = (np.array(v, float) for v in zip(*points))
    return lambda x: np.interp(x, xs, vs)


def _steps(points):
    """A function of x from ((x, value), ...): the value from each x on."""
    xs, vs = (np.array(v, float) for v in zip(*points))
    return lambda x: vs[np.clip(np.searchsorted(xs, x, side="right") - 1, 0, vs.size - 1)]


class Case:
    """One case: ``slope`` ((x, S), ...) piecewise constant; ``b``, ``B``, ``H``
    breakpoint tables (linear between); ``Q`` piecewise constant; ``level`` None
    (normal flow at base level) or the depth at base level [m]."""

    def __init__(self, name, what, slope, b=B0, B=VALLEY, H=DEEP, Q=Q0, level=None):
        self.name, self.what, self.level = name, what, level
        self.slope_table = slope
        tab = lambda v: v if isinstance(v, (list, tuple)) else ((0.0, v), (LENGTH, v))
        self._b, self._B, self._H = _table(tab(b)), _table(tab(B)), _table(tab(H))
        self._Q = _steps(Q if isinstance(Q, (list, tuple)) else ((0.0, Q),))
        self._S = _steps(slope)
        # places where something changes: a test may leave out their surroundings
        marks = [x for x, _ in slope[1:]]
        for v in (b, B, H):
            if isinstance(v, (list, tuple)):
                marks += [x for x, _ in v[1:-1]]
        if isinstance(Q, (list, tuple)):
            marks += [x for x, _ in Q[1:]]
        self.marks = sorted(set(marks))

    def b(self, x): return self._b(x)
    def B(self, x): return self._B(x)
    def H(self, x): return self._H(x)
    def Q(self, x): return self._Q(x)
    def S0(self, x): return self._S(x)

    def zt(self, x):
        """Thalweg elevation: zero at base level, by the slope table."""
        xs = np.array([p[0] for p in self.slope_table] + [LENGTH])
        Ss = np.array([p[1] for p in self.slope_table])
        drop = np.concatenate([[0.0], np.cumsum(Ss * np.diff(xs))])      # fall from the head
        return drop[-1] - np.interp(x, xs, drop)


# The floodplain's four forms (AW, 2026-12-04; no relief): its Manning's n
# (None: the channel's resistance, n = 0.0303) and the Debord formula.
ROUGH_N = 0.06
FLOODPLAINS = {"plain": dict(n=None, debord=False), "rough": dict(n=ROUGH_N, debord=False),
               "debord": dict(n=None, debord=True), "rough_debord": dict(n=ROUGH_N, debord=True)}


def gravel_section(floodplain="plain"):
    from fluvtree.closures.gravel import GravelClosure
    c = GravelClosure(D=D)
    f = FLOODPLAINS[floodplain]
    K = c._resistance_coefficient()
    return Section(K, K if f["n"] is None else 1.0 / f["n"], c.hydraulic_radius, debord=f["debord"])


def slope_for_froude(Fr, b=B0, Q=Q0, sec=None):
    """Bed slope at which normal flow in bank has the Froude number
    u / sqrt(g h) = ``Fr``."""
    sec = sec or gravel_section()
    h = ((Q / b) ** 2 / (G * Fr * Fr)) ** (1.0 / 3.0)
    return sec.S(h, DEEP, b, VALLEY, Q)


def _cases():
    sec = gravel_section()
    sf = lambda Fr, b=B0, Q=Q0: slope_for_froude(Fr, b, Q, sec)
    hn = lambda Fr, b=B0, Q=Q0: ((Q / b) ** 2 / (G * Fr * Fr)) ** (1.0 / 3.0)
    mid = 0.5 * LENGTH
    out = []
    add = lambda *a, **k: out.append(Case(*a, **k))
    for Fr in (0.2, 0.5, 0.8, 0.95, 1.05, 1.3, 2.0):
        add("U_Fr%g" % Fr, "uniform, in bank, Froude %g" % Fr, ((0.0, sf(Fr)),))
    add("L_Fr0.5_high", "Froude 0.5, level at base level 1.5 times the normal depth (backwater)",
        ((0.0, sf(0.5)),), level=1.5 * hn(0.5))
    add("L_Fr0.5_low", "Froude 0.5, level 0.8 times the normal depth (drawdown)",
        ((0.0, sf(0.5)),), level=0.8 * hn(0.5))
    add("L_Fr0.95_high", "Froude 0.95, level 1.5 times the normal depth",
        ((0.0, sf(0.95)),), level=1.5 * hn(0.95))
    add("L_Fr1.3_drowned", "Froude 1.3, level 3 times the normal depth (a jump inside the reach)",
        ((0.0, sf(1.3)),), level=3.0 * hn(1.3))
    for a, c in ((0.45, 1.28), (1.28, 0.45), (0.3, 0.7), (1.2, 2.0), (2.0, 1.2), (0.8, 1.1), (1.1, 0.8)):
        add("S_Fr%g_to_%g" % (a, c), "bed slope changes at 10 km: Froude %g above, %g below" % (a, c),
            ((0.0, sf(a)), (mid, sf(c))))
    add("S_steep_step", "Froude 0.5, with 2 km at Froude 1.5 in the middle",
        ((0.0, sf(0.5)), (mid - 1000.0, sf(1.5)), (mid + 1000.0, sf(0.5))))
    add("S_mild_step", "Froude 1.5, with 2 km at Froude 0.5 in the middle",
        ((0.0, sf(1.5)), (mid - 1000.0, sf(0.5)), (mid + 1000.0, sf(1.5))))
    narrow = ((0.0, 100.0), (mid - 1000.0, 100.0), (mid + 1000.0, 50.0), (LENGTH, 50.0))
    widen = ((0.0, 50.0), (mid - 1000.0, 50.0), (mid + 1000.0, 100.0), (LENGTH, 100.0))
    throat = ((0.0, 100.0), (mid - 1000.0, 100.0), (mid, 40.0), (mid + 1000.0, 100.0), (LENGTH, 100.0))
    xs = np.linspace(2000.0, LENGTH - 2000.0, 321)
    wave = [(0.0, 100.0)] + [(float(x), float(100.0 * (1.0 + 0.3 * np.sin(2.0 * np.pi * (x - 2000.0) / 4000.0))))
                             for x in xs] + [(LENGTH, 100.0)]
    for Fr in (0.5, 1.5):
        add("W_narrows_Fr%g" % Fr, "width 100 to 50 m over 2 km; Froude %g at 100 m" % Fr, ((0.0, sf(Fr)),), b=narrow)
        add("W_widens_Fr%g" % Fr, "width 50 to 100 m over 2 km; Froude %g at 100 m" % Fr, ((0.0, sf(Fr)),), b=widen)
    add("W_throat_Fr0.7", "width 100 to 40 to 100 m over 2 km; Froude 0.7 at 100 m", ((0.0, sf(0.7)),), b=throat)
    for Fr in (0.5, 1.3):
        add("W_waves_Fr%g" % Fr, "width 100 m +/- 30 %% with a wavelength of 4 km; Froude %g at 100 m" % Fr,
            ((0.0, sf(Fr)),), b=wave)
    low = 0.5                                              # banks 0.5 m high: the flow is over them
    add("F_uniform_mild", "banks 0.5 m high, valley 300 m; slope of in-bank Froude 0.3", ((0.0, sf(0.3)),), H=low)
    add("F_uniform_steeper", "banks 0.5 m high, valley 300 m; slope of in-bank Froude 0.45", ((0.0, sf(0.45)),), H=low)
    add("F_valley_narrows", "banks 0.5 m, valley 300 to 150 to 300 m over 4 km; slope of in-bank Froude 0.3",
        ((0.0, sf(0.3)),), H=low,
        B=((0.0, 300.0), (mid - 2000.0, 300.0), (mid, 150.0), (mid + 2000.0, 300.0), (LENGTH, 300.0)))
    add("F_banks_fall", "banks fall from 2 m to 0.3 m over 4 km: the flow leaves the channel; in-bank Froude 0.3",
        ((0.0, sf(0.3)),), H=((0.0, 2.0), (mid - 2000.0, 2.0), (mid + 2000.0, 0.3), (LENGTH, 0.3)))
    add("F_backwater", "banks 0.5 m; level at base level 2 m (backwater over the floodplain); in-bank Froude 0.3",
        ((0.0, sf(0.3)),), H=low, level=2.0)
    add("F_break", "banks 0.3 m; slope of in-bank Froude 0.45 then 1.5", ((0.0, sf(0.45)), (mid, sf(1.5))), H=0.3)
    add("F_jump", "banks 0.3 m; slope of in-bank Froude 1.5 then 0.45", ((0.0, sf(1.5)), (mid, sf(0.45))), H=0.3)
    for Fr in (0.5, 1.3):
        add("Q_rises_Fr%g" % Fr, "discharge 100 then 150 m3/s from 10 km; Froude %g at 100 m3/s" % Fr,
            ((0.0, sf(Fr)),), Q=((0.0, 100.0), (mid, 150.0)))
    return {c.name: c for c in out}


CASES = _cases()


def _critical(sec, H, b, B, Q, cache):
    """Depth of least specific energy, and whether the specific energy has two
    minima (then the lower one is taken)."""
    key = (round(H, 9), round(b, 9), round(B, 9), round(Q, 9))
    if key not in cache:
        hs = np.exp(np.linspace(math.log(0.01), math.log(30.0), 400))
        Es = np.array([sec.E(h, H, b, B, Q) for h in hs])
        low = np.where((Es[1:-1] < Es[:-2]) & (Es[1:-1] <= Es[2:]))[0] + 1
        k = low[np.argmin(Es[low])]
        r = minimize_scalar(lambda h: sec.E(h, H, b, B, Q), bounds=(hs[k - 1], hs[k + 1]),
                            method="bounded", options=dict(xatol=1e-12))
        cache[key] = (r.x, low.size > 1)
    return cache[key]


def reference(case, dxr=2.0, sec=None):
    """Mixed-regime profile of ``case`` on nodes ``dxr`` apart: x, depth,
    critical depth, the places of its jumps, and whether any section's specific
    energy had two minima."""
    sec = sec or gravel_section()
    x = np.arange(0.0, LENGTH + 0.5 * dxr, dxr)
    n = x.size
    z, b, B, H, Q = (np.asarray(f(x), float) for f in (case.zt, case.b, case.B, case.H, case.Q))
    S0 = case.S0(x)
    cache = {}
    crit = [_critical(sec, H[j], b[j], B[j], Q[j], cache) for j in range(n)]
    hc = np.array([c[0] for c in crit])
    two = any(c[1] for c in crit)
    E = lambda j, h: sec.E(h, H[j], b[j], B[j], Q[j])
    Sf = lambda j, h: sec.S(h, H[j], b[j], B[j], Q[j])
    normal = lambda j: brentq(lambda h: Sf(j, h) - S0[j], 1e-4, 60.0, xtol=1e-13)
    sub, sup = np.full(n, np.nan), np.full(n, np.nan)
    h_out = normal(n - 1) if case.level is None else float(case.level)
    sub[-1] = max(h_out, hc[-1])
    for j in range(n - 2, -1, -1):                    # upstream, subcritical branch
        rhs = z[j + 1] + E(j + 1, sub[j + 1]) + 0.5 * Sf(j + 1, sub[j + 1]) * dxr
        f = lambda h: z[j] + E(j, h) - 0.5 * Sf(j, h) * dxr - rhs
        sub[j] = brentq(f, hc[j], 60.0, xtol=1e-13) if f(hc[j]) < 0 else hc[j]
    control = np.isclose(sub, hc, rtol=0, atol=1e-10)
    h_in = normal(0)
    if h_in < hc[0]:
        sup[0] = h_in
    for j in range(n - 1):                            # downstream, supercritical branch
        if np.isnan(sup[j]):
            if control[j]:
                sup[j] = hc[j]
            else:
                continue
        rhs = z[j] + E(j, sup[j]) - 0.5 * Sf(j, sup[j]) * dxr
        f = lambda h: z[j + 1] + E(j + 1, h) + 0.5 * Sf(j + 1, h) * dxr - rhs
        ok = f(hc[j + 1]) < 0 and f(1e-4) > 0
        sup[j + 1] = brentq(f, 1e-4, hc[j + 1], xtol=1e-13) if ok else hc[j + 1]
    M = lambda j, h: sec.M(h, H[j], b[j], B[j], Q[j])
    h = sub.copy()
    for j in range(n):
        if not np.isnan(sup[j]) and M(j, sup[j]) > M(j, sub[j]):
            h[j] = sup[j]
    fast = h < hc - 1e-9
    jumps = x[1:][fast[:-1] & ~fast[1:]]
    return dict(x=x, h=h, hc=hc, jumps=jumps, two_minima=two)


def solver(case, dx, floodplain="plain"):
    """The evolving-channel solver with its width held on ``case``, nodes ``dx``
    apart from the head to one node short of base level, and the nodes' x;
    ``floodplain``: one of ``FLOODPLAINS``."""
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.processes import build_network
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    x = np.arange(0.0, LENGTH - 0.5 * dx, dx)
    zt = case.zt(x)
    end = np.array([LENGTH])
    nw = build_network([[]], [[]], x=[x], z=[zt + case.H(x)], Q=[np.asarray(case.Q(x), float)],
                       B=[np.asarray(case.B(x), float)], S0=float(case.S0(end)[0]), x_bl=LENGTH,
                       z_bl=float(case.H(end)[0]), Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.asarray(case.b(x), float))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = FLOODPLAINS[floodplain]
        s = EvolvingChannelSolver(nw, GravelClosure(D=D), Xi=0.1, width="fixed", g=G,
                                  floodplain_manning_n=f["n"],
                                  floodplain_interaction="debord" if f["debord"] else None,
                                  water_level="normal" if case.level is None else float(case.level))
    return s, x


def check_section(sec=None, floodplain="plain"):
    """Largest relative difference between ``Section`` and the solver's own
    section, in friction slope and specific energy, over depths from 0.05 to
    10 m in and over the banks."""
    sec = sec or gravel_section(floodplain)
    s, x = solver(CASES["F_uniform_mild"], 1000.0, floodplain)
    worst = 0.0
    one = np.ones(1)
    for H in (0.3, 0.5, 2.0, 30.0):
        for b, B in ((100.0, 300.0), (40.0, 150.0)):
            for h in np.exp(np.linspace(math.log(0.05), math.log(10.0), 40)):
                o = s._section(h * one, H * one, b * one, 150.0 * one, B * one, rouse=False)
                worst = max(worst, abs(o["S"][0] / sec.S(h, H, b, B, 150.0) - 1.0),
                            abs(o["E"][0] / sec.E(h, H, b, B, 150.0) - 1.0))
    return worst
