"""One variant of the solver's trial options (2026-12-02) on one case.
Arguments: energy form (centered | step | blend); blend weight; friction weight
(on the upper node, standard step; environment HEAD_WEIGHT: the same in the
reach below a head; ALLOW_RISING: with the cells' own capacities, states with
the energy line rising between two nodes are not refused); face rule (section | centers |
upwind2, the three-cell face, with environment KAPPA and LIMITER); upstream
weight at the face; case; wall budget [s].
Cases:
  match_gravel, match_sand2, match_sand05   Xi = 1, banks of widening time 1e-6 yr,
      supply x 2 (gravel, sand2) or x 0.5 (sand05), 20 steps of 100 yr, the base
      model (FiniteVolumeSolver, backward Euler) in the same parts. Printed:
      largest |floodplain - base model's bed| [m]; largest |valley mean - bed| [m];
      head floodplain [m]; parts.
  breaker   the run that broke the standard step on 2026-11-28: sand, supply x 2,
      Xi = 1, banks 1e-6 yr, 14 steps of 0.1 yr. Printed: parts of each step.
  bw025, bw5   the sand backwater (Xi 0.1, banks 0.07 yr, water level 3 m above
      the valley floor at base level, supply the initial channel's load), steps of
      0.25 yr to 20 yr, or of 5 yr to 500 yr. Printed: years reached; parts; least
      energy slope between two nodes over the bed slope; outlet bank height.
Every case also prints, for the last state: solves not converged; the largest
alternation along the reach of the channel width, the bank height and the drop
of the energy line, each as |x[k] - (x[k-1] + x[k+1]) / 2| over the mean of the
three; wall seconds.
Run: PYTHONPATH=../../src python forms_matrix.py step 1 0.5 centers 0.75 bw5 240"""
import os, sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, net, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
form, wb, psi, rule, au, case, wall = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), sys.argv[6], float(sys.argv[7])
def make(*a, **k):
    s = EvolvingChannelSolver(*a, **k)
    s._energy_form, s._energy_blend, s._friction_weight, s._face_rule, s._face_upwind = form, wb, psi, rule, au
    if os.environ.get("HEAD_WEIGHT"): s._friction_weight_head = float(os.environ["HEAD_WEIGHT"])
    s._allow_rising_energy = bool(os.environ.get("ALLOW_RISING"))
    if os.environ.get("KAPPA"): s._face_kappa = float(os.environ["KAPPA"])
    if os.environ.get("LIMITER"): s._face_limiter = os.environ["LIMITER"]
    if os.environ.get("RATIO"): s._face_ratio = os.environ["RATIO"]   # of the law face: power | bounded
    if os.environ.get("LOGFACE"):   # the three-cell slope on logarithms of the loads; negative trial loads not refused
        s._face_log, s._refuse_negative_loads = True, False
    if os.environ.get("LOGFLOOR"): s._face_log_floor = float(os.environ["LOGFLOOR"])
    return s
def alt(x):
    x = np.asarray(x, float); m = (x[:-2] + x[1:-1] + x[2:]) / 3
    return float(np.max(np.abs(x[1:-1] - 0.5 * (x[:-2] + x[2:])) / np.abs(m)))
tag = "head %s | " % os.environ.get("HEAD_WEIGHT", "-") + ("kappa %s limiter %s | " % (os.environ.get("KAPPA", "-1"), os.environ.get("LIMITER", "none")) if rule in ("upwind2", "law") else "") + "%-8s w %.2f psi %.2f | faces %-7s a_u %.2f | %-12s" % (form, wb, psi, rule, au, case)
t0 = time.time(); out = ""; s = None
try:
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        if case.startswith("match"):
            name, factor = {"match_gravel": ("gravel", 2.0), "match_sand2": ("sand", 2.0), "match_sand05": ("sand", 0.5)}[case]
            r = RIVERS[name]; rn, rb = net(r, factor), net(r, factor)
            s = make(rn, r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6)); fv = FiniteVolumeSolver(rb, r["c"]); parts = 0; k = 0
            while k < 20 and time.time() - t0 < wall:
                s.evolve(1, 100 * YR); parts += s.last_substeps; k += 1
                for part in s.last_substep_lengths:
                    fv._zold2 = None; fv.evolve(nt=1, dt=part, step_control=False)
            zb = rb.get_segment_field(0, "z"); m = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
            out = "steps %d of 20; floodplain - bed %.4f m; valley mean - bed %.4f m; head floodplain %.3f m; parts %d" % (k, np.max(np.abs(s.z_f - zb)), np.max(np.abs(m - zb)), s.z_f[0], parts)
        elif case == "breaker":
            r = RIVERS["sand"]; s = make(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6)); parts = []
            for k in range(14):
                if time.time() - t0 > wall: parts.append("budget"); break
                s.evolve(1, 0.1 * YR); parts.append(s.last_substeps)
            out = "parts per step %s" % parts
        else:
            dt_yr, years = {"bw025": (0.25, 20.0), "bw5": (5.0, 500.0)}[case]
            r = RIVERS["sand"]; X = r["X"]
            def network(Qs):
                return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                                     B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
            k_w = k_w_for_widening_time(r, 0.07); first = EvolvingChannelSolver(network(1e-6), r["c"], Xi=0.1, k_w=k_w)
            sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
            s = make(network(Qs), r["c"], Xi=0.1, k_w=k_w, water_level=3.0); parts = 0; k = 0; nt = int(round(years / dt_yr))
            while k < nt and time.time() - t0 < wall:
                s.evolve(1, dt_yr * YR); parts += s.last_substeps; k += 1
            q = s._section(s.h, s.z_f - s.z_t, s.b); Sf = s._face_slope(s.z_t, q)
            out = "reached %.2f of %g yr; parts %d; least energy slope / S0 %.4f; outlet bank %.3f m; erased %s" % (k * dt_yr, years, parts, Sf.min() / r["S0"], (s.z_f - s.z_t)[s._out], int(np.sum(s._closed)) if s._closed is not None else 0)
        unc = sum("did not converge" in str(x.message) for x in wlist)
except Exception as e:
    out += " STOPPED: %r" % (e,); unc = -1
if s is not None:
    q = s._section(s.h, s.z_f - s.z_t, s.b); lev = s.z_t + q["E"]
    out += " | not converged %d; alternation: width %.4f, bank %.4f, energy drop %.4f" % (unc, alt(s.b), alt(s.z_f - s.z_t), alt(lev[:-1] - lev[1:]))
print("%s | %s | %.0f s" % (tag, out, time.time() - t0), flush=True)
