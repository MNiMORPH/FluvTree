"""Minimal reproductions of relief's refusals and inconsistencies at 4143c3c. Run from worktree root."""
import sys, os, warnings, traceback
import numpy as np
ROOT = os.getcwd()
sys.path.insert(0, os.path.join(ROOT, "src")); sys.path.insert(0, os.path.join(ROOT, "tests"))
sys.path.insert(0, os.path.join(ROOT, "docs", "analysis-stage2-benchmark"))
warnings.simplefilter("ignore")
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import mixed_regime_cases as M
r = RIVERS["gravel"]
def gravel(**kw):
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    return EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07), **kw)
print("R1: default face rule 'law', relief 0.1 m set after construction, one step of 1 yr")
s = gravel(); s._floodplain_relief = 0.1
try:
    s.evolve(nt=1, dt=YR); print("  ran")
except Exception as e:
    print("  %s: %s" % (type(e).__name__, e))
print("R2: flow_parts='two', relief 0.1 m, solve_flow on F_uniform_mild")
s, x = M.solver(M.CASES["F_uniform_mild"], 1000.0); s.flow_parts = "two"; s._floodplain_relief = 0.1
try:
    s.solve_flow(stability_floor=None); print("  ran")
except Exception as e:
    print("  %s: %s" % (type(e).__name__, e))
print("R3: start with relief set after construction (the start ignores it): width law at the start, cell 0")
for rel in (0.0, 0.03, 0.1, 0.2, 0.3):
    s = gravel(); s._floodplain_relief = rel
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    tb = 1000 * 9.805 * sec["Rc"] * sec["S_channel"] / (1 + s.closure.epsilon)
    print("  s = %.2f m: b %.3f m, h %.4f m, H %.4f m, bank stress / threshold %.5f, widening*k_w %.3e, narrowing*k_n %.3e m/s, Qf/(Qc+Qf) %.4f"
          % (rel, s.b[0], s.h[0], (s.z_f - s.z_t)[0], tb[0] / s._tau_c, s.k_w * sec["widening"][0], s.k_n * sec["narrowing"][0], sec["share"][0]))
print("R4: hydraulics_form='scaled' with relief: the face depth (scaled, flat) against the plain one (relief)")
s = gravel(hydraulics_form="scaled"); s._floodplain_relief = 0.2
Hh = (s.z_f - s.z_t)[:3]; bb = s.b[:3]; BB = s._Bn[:3]; QQ = s._Qn[:3]; S = np.full(3, 0.005)
h_sc = s._face_depth(Hh, bb, BB, QQ, S, s.h[:3])
s.hydraulics_form = "plain"
h_pl = s._face_depth(Hh, bb, BB, QQ, S, s.h[:3])
print("  scaled face depth", h_sc, " plain", h_pl, " section S at the scaled depth", s._section(h_sc, Hh, bb, QQ, BB)["S"])
print("R5: width='fixed' start, F_uniform_mild (banks 0.5 m), relief set after: friction slope of start vs bed slope")
s, x = M.solver(M.CASES["F_uniform_mild"], 1000.0)
S0 = M.CASES["F_uniform_mild"].S0(x)[0]
for rel in (0.0, 0.3):
    s._floodplain_relief = rel
    print("  s = %.1f: h %.4f, S_f/S0 %.4f" % (rel, s.h[0], s._section(s.h, s.z_f - s.z_t, s.b)["S"][0] / S0))
