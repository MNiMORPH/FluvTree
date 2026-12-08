"""The fixed-channel cases of tests/mixed_regime_cases.py built with a floodplain
relief and a flow option: the same set-up as ``mixed_regime_cases.solver``, with
``_floodplain_relief`` given to the constructor (so the start sees it) and
``flow_parts``. Run scripts from the worktree root."""
import os
import sys
import warnings

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
for p in ("src", "tests", os.path.join("docs", "analysis-stage2-benchmark")):
    sys.path.insert(0, os.path.join(ROOT, p))

import mixed_regime_cases as M                      # noqa: E402


def solver(case, dx, floodplain="plain", relief=0.0, flow_parts="divided"):
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.processes import build_network
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    x = np.arange(0.0, M.LENGTH - 0.5 * dx, dx)
    zt = case.zt(x)
    end = np.array([M.LENGTH])
    nw = build_network([[]], [[]], x=[x], z=[zt + case.H(x)], Q=[np.asarray(case.Q(x), float)],
                       B=[np.asarray(case.B(x), float)], x_bl=M.LENGTH,
                       z_bl=float(case.H(end)[0]), Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.asarray(case.b(x), float))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = M.FLOODPLAINS[floodplain]
        s = EvolvingChannelSolver(nw, GravelClosure(D=M.D), Xi=0.1, width="fixed", g=M.G,
                                  floodplain_manning_n=f["n"],
                                  floodplain_interaction="debord" if f["debord"] else None,
                                  water_level="normal" if case.level is None else float(case.level),
                                  flow_parts=flow_parts, floodplain_relief=relief,
                                  relief_floor=False)     # the relief alone, as analyzed here
    return s, x


class ReliefSection(M.Section):
    """``mixed_regime_cases.Section`` with a floodplain relief ``s`` [m]: the
    floodplain's ground spread evenly over the bank top plus and minus s, each
    band a wide flow at its own depth (the solver's ``_flow``), written out here
    in scalars; the specific force takes the bands' hydrostatic force,
    0.5 W mean(depth**2). With s = 0 it is the flat ``Section``."""

    def __init__(self, K, Kfp, use_R, s, g=M.G, debord=False):
        super().__init__(K, Kfp, use_R, g, debord)
        self.s = float(s)

    def _bands(self, h, H):
        Hp = max(H, 0.0)
        x = h - Hp
        return max(x + self.s, 0.0), max(x - self.s, 0.0)

    def parts(self, h, H, b, B):
        if self.s == 0:
            return super().parts(h, H, b, B)
        import math
        s = self.s
        Hp = max(H, 0.0)
        W = B - b
        up, dn = self._bands(h, H)
        y = (up * up - dn * dn) / (4.0 * s)
        A_c = b * h
        R_c = A_c / (b + 2.0 * min(h, Hp)) if self.use_R else h
        K_c = self.K * A_c * R_c ** (2.0 / 3.0)
        A_f = W * y
        if A_f > 0:
            m = (up ** (8.0 / 3.0) - dn ** (8.0 / 3.0)) / ((16.0 / 3.0) * s)
            K_f = self.Kfp * W * m
            R_f = (m / y) ** 1.5
            if self.debord:
                A0 = 0.9 * (self.Kfp / self.K) ** (1.0 / 6.0)
                r = R_f / R_c
                A = A0 if r >= 0.3 else 0.5 * (1.0 - A0) * math.cos(math.pi * r / 0.3) + 0.5 * (1.0 + A0)
                K_c, K_f = A * K_c, K_f * math.sqrt(1.0 + A_c / A_f * (1.0 - A * A))
        else:
            K_f = 0.0
        return y, W, A_c, K_c, A_f, K_f

    def M(self, h, H, b, B, Q):
        if self.s == 0:
            return super().M(h, H, b, B, Q)
        y, W, A_c, K_c, A_f, K_f = self.parts(h, H, b, B)
        Kt, A = K_c + K_f, A_c + A_f
        beta = (K_c ** 2 / A_c + (K_f ** 2 / A_f if A_f > 0 else 0.0)) / (Kt ** 2 / A)
        up, dn = self._bands(h, H)
        return beta * Q * Q / (self.g * A) + 0.5 * b * h * h + 0.5 * W * (up ** 3 - dn ** 3) / (6.0 * self.s)


def relief_section(floodplain="plain", relief=0.0):
    from fluvtree.closures.gravel import GravelClosure
    c = GravelClosure(D=M.D)
    f = M.FLOODPLAINS[floodplain]
    K = c._resistance_coefficient()
    return ReliefSection(K, K if f["n"] is None else 1.0 / f["n"], c.hydraulic_radius, relief,
                         debord=f["debord"])


def check_relief_section(floodplain, relief):
    """Largest relative difference between ``ReliefSection`` and the solver's
    own section, in friction slope and specific energy (as ``check_section``)."""
    import math
    sec = relief_section(floodplain, relief)
    s, x = solver(M.CASES["F_uniform_mild"], 1000.0, floodplain, relief)
    worst, one = 0.0, np.ones(1)
    for H in (0.3, 0.5, 2.0, 30.0):
        for b, B in ((100.0, 300.0), (40.0, 150.0)):
            for h in np.exp(np.linspace(math.log(0.05), math.log(10.0), 40)):
                o = s._section(h * one, H * one, b * one, 150.0 * one, B * one, rouse=False)
                worst = max(worst, abs(o["S"][0] / sec.S(h, H, b, B, 150.0) - 1.0),
                            abs(o["E"][0] / sec.E(h, H, b, B, 150.0) - 1.0))
    return worst
