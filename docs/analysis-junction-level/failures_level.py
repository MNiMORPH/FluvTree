"""
Item 4: the 4:1 cases behind F1, F2 and F3 of docs/analysis-confluence-flow/
REPORT.md, rerun with junction="level" (the solver's constructor argument),
beside the energy rule. Each line names the rule and the reference it is
scored against. References: confluence_cases.network_reference on 2-m nodes,
rule "energy" (the tributary stepped from the trunk's section) or "stage"
(equal water surface at the junction: the tributary's section on the trunk's
thalweg at the trunk's depth, or at the tributary's critical depth where the
trunk's depth is below it). NOT an outside model. Options as the harness's
"floor+fit" (_energy_floor 0.1, _friction_fit 10/3, _outlet_fit True) unless
named "defaults".

F1 (min_junction_friction.py): sub+sub>sup and sub+sub>sub at 4:1, tributary
   2's last node (0.4 m2/s); for the level rule the friction terms of its
   junction row, now with the section below it (tributary geometry at the
   trunk's depth) in place of the trunk's.
F2 (min_supercritical_arrival.py): sup+sup>sup 4:1, the trunk's first node
   and tributary 1's last five nodes (depth, Froude).
F3 (min_choke.py): sub+sub>sub 4:1, tributary 1's last three nodes, both
   starts, defaults and floor+fit.

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/failures_level.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import level_cases as LC                # noqa: E402

N = LC.N
print(__doc__)
print("Provenance:", N.provenance())


def at(ref, k, x):
    return ref["%d_h" % k][np.searchsorted(ref["%d_x" % k], x - 1e-6)]


def run(nc, dx, rule, opt="floor+fit"):
    s, xs = LC.solver(nc, dx, rule)
    (h, ok), (hb, okb) = N.solve(s, N.OPTIONS[opt])
    for k, v in N.OPTIONS[opt].items():
        setattr(s, k, v)
    return s, xs, h, ok, okb, float(np.max(np.abs(h - hb)))


print("\nF1")
for (case, dx) in [(("sub", "sub", "sup"), 100.0), (("sub", "sub", "sup"), 1000.0),
                   (("sub", "sub", "sub"), 1000.0)]:
    nc = N.NetCase(*case, ratio="4:1")
    refs = {r: LC.cached_reference(nc, r) for r in ("energy", "stage")}
    for rule, refname in (("energy", "energy"), ("level", "stage"), ("level", "energy")):
        s, xs, h, ok, okb, dab = run(nc, dx, rule)
        nt = xs[0].size
        j, m = 2 * nt - 1, 2 * nt
        hr = at(refs[refname], 1, xs[1][-1])
        H = s.z_f - s.z_t
        sec = s._section(h, H, s.b)
        psi = s._fitted_weight(sec, h)[0]
        if rule == "level":
            fitted = s._fitted_weight(sec, h)
            hv, sv = s._junction_below(h, H, s.b, fitted)      # sets the weight in fitted
            psi, Sd = fitted[0], sv["S"][j]
        else:
            Sd = sec["S"][m]
        L = s._Ldown[j]
        far = np.abs(xs[1] - N.XJ) > 500.0
        e1 = np.abs(h[nt:2 * nt] - refs[refname]["1_h"][np.searchsorted(refs[refname]["1_x"],
                                                                         xs[1] - 1e-6)])
        e1 = e1 / refs[refname]["1_h"][np.searchsorted(refs[refname]["1_x"], xs[1] - 1e-6)]
        print("  %-16s dx %5g rule %-6s vs %-6s ref: t2 last node h %.4f ref %.4f rel. error %.4f; "
              "t2 far %.4f; psi %.4f, psi L S_j %.4f m, (1 - psi) L S_below %.4f m (S_below %.5f); "
              "converged %s %s" % (nc.name, dx, rule, refname, h[j], hr, abs(h[j] - hr) / hr,
                                  e1[far].max(), psi[j], psi[j] * L * sec["S"][j],
                                  (1 - psi[j]) * L * Sd, Sd, ok, okb))

print("\nF2")
nc = N.NetCase("sup", "sup", "sup", "4:1")
refs = {r: LC.cached_reference(nc, r) for r in ("energy", "stage")}
for dx in (10.0, 100.0, 1000.0):
    for rule, refname in (("energy", "energy"), ("level", "stage")):
        s, xs, h, ok, okb, dab = run(nc, dx, rule)
        nt = xs[0].size
        m = 2 * nt
        q = s._Qn / s.b
        Fr = q / np.sqrt(N.G * h ** 3)
        e = [abs(h[a] - at(refs[refname], 0, xs[0][a])) / at(refs[refname], 0, xs[0][a])
             for a in range(nt)]
        print("  dx %5g rule %-6s vs %-6s ref: trunk first node h %.4f (ref %.4f, trunk normal %.4f); "
              "t1 last five h %s (Fr %s) ref %.4f; t1 largest error %.4f; converged %s %s"
              % (dx, rule, refname, h[m], refs[refname]["2_h"][0], N.hn_of(1.3, 1.0),
                 ", ".join("%.4f" % v for v in h[nt - 5:nt]),
                 ", ".join("%.2f" % v for v in Fr[nt - 5:nt]), at(refs[refname], 0, xs[0][-1]),
                 max(e), ok, okb))

print("\nF3")
nc = N.NetCase("sub", "sub", "sub", "4:1")
refs = {r: LC.cached_reference(nc, r) for r in ("energy", "stage")}
q1 = nc.tribs[0].Q / nc.tribs[0].b
print("  reference t1 last node (x 9998): energy rule %.4f, stage rule %.4f; critical %.4f"
      % (refs["energy"]["0_h"][-1], refs["stage"]["0_h"][-1], (q1 * q1 / N.G) ** (1 / 3)))
for opt in ("defaults", "floor+fit"):
    for dx in (10.0, 100.0, 1000.0):
        for rule, refname in (("energy", "energy"), ("level", "stage")):
            s, xs, h, ok, okb, dab = run(nc, dx, rule, opt)
            nt = xs[0].size
            parts = ["x %g: h %.4f Fr %.2f ref %.4f" % (xs[0][j], h[j], q1 / np.sqrt(N.G * h[j] ** 3),
                                                        at(refs[refname], 0, xs[0][j]))
                     for j in range(nt - 3, nt)]
            print("  %-9s dx %5g rule %-6s vs %-6s ref: converged %-5s %-5s max|hA-hB| %.1e | %s"
                  % (opt, dx, rule, refname, ok, okb, dab, "; ".join(parts)))

print("\nThe section below a tributary where the trunk's depth is below the tributary's critical depth")
print("(sub+sub>sup 4:1: tributary 1, 1.6 m2/s, into the trunk at Froude 1.3, level rule, floor+fit).")
print("Columns: trunk first node depth h_m; tributary 1's critical depth h_c; the section below at h_m:")
print("specific energy with all of the velocity head E_v, the floor's drop D there, E_v - D; the same")
print("section at h_c: E_c - D_c; tributary 1's last node and its relative error against the stage")
print("reference (which holds that node's section at x = 10 km at h_c), and t1's far error.")
nc = N.NetCase("sub", "sub", "sup", "4:1")
ref = LC.cached_reference(nc, "stage")
for dx in (10.0, 100.0, 1000.0):
    s, xs, h, ok, okb, dab = run(nc, dx, "level")
    nt = xs[0].size
    t, m = nt - 1, 2 * nt
    H = np.maximum(s.z_f - s.z_t, 0.0)
    hc = (s._Qn[t] / s.b[t]) ** (2.0 / 3.0) / N.G ** (1.0 / 3.0)
    vals = []
    for d in (h[m], hc):
        hv = h.copy()
        hv[t] = d
        E = s._floor_raw(hv, H, s.b)[0]
        D = s._floor_drop(hv, E, H, s.b, 0.1)[0]
        vals.append((E[t], D[t]))
    hr = at(ref, 0, xs[0][-1])
    e = np.abs(h[:nt] - ref["0_h"][np.searchsorted(ref["0_x"], xs[0] - 1e-6)]) \
        / ref["0_h"][np.searchsorted(ref["0_x"], xs[0] - 1e-6)]
    far = np.abs(xs[0] - N.XJ) > 500.0
    print("  dx %5g: h_m %.4f h_c %.4f | E_v %.4f D %.4f E_v - D %.4f | E_c - D_c %.4f | t1 last h %.4f "
          "ref %.4f error %.4f; t1 far %.4f" % (dx, h[m], hc, vals[0][0], vals[0][1],
                                                vals[0][0] - vals[0][1], vals[1][0] - vals[1][1],
                                                h[t], hr, abs(h[t] - hr) / hr, e[far].max()))
