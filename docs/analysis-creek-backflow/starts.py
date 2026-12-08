"""
Step 3: the reversed creek from different starts, along a continuation in base level, and the
floodplain's energy balance across the creek's last reach into the trunk (the light Y, flow_parts "two",
no floor, friction_fit None, split_weight None unless named; rows.py's prepare and solve).
  (a) starts at +1.0 m: the solver's (h of the state, sigma of the divided split); h and sigma of the
      split-weight solution (phi9 0.83); the solver's h with sigma 0; the solver's h times 1.1 and 0.9;
      the split-weight solution's h with sigma of the divided split there. Printed: converged, phi9,
      max |h - h_reversed| over the nodes.
  (b) continuation: base level +0.50 to +1.00 m by 0.05, each solve from the one before, both junctions.
      Printed: phi9, Q_c9, ws9 - ws10 (the creek's last water surface less the trunk's first).
  (c) junction "energy": the trunk's first floodplain row Gf[10] is a sum, by each tributary's share of
      the discharge w, of each tributary's floodplain row across its last reach. Each term alone is
      measured by evaluating the rows with the other tributary's share set to 0 (and divided by w).
      junction "level": the creek's floodplain level at node 9 against the trunk's water surface at 10
      (no row joins them).
Run: PYTHONPATH=../../src:../analysis-two-flow python starts.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
from rows import prepare, solve


def phi9(s, h, sig):
    p = s._parts_two(h, sig, np.maximum(s.z_f - s.z_t, 0), s.b, s._Qn, s._Bn)
    return p["Qf"][9] / s._Qn[9], p


if __name__ == "__main__":
    print(__doc__)
    n_ = None
    for junction in ("level", "energy"):
        print("\n=== junction %s" % junction)
        net, s = prepare(junction, None)
        n = s._n
        h_r, sig_r, ok = solve(s)
        net2, s2 = prepare(junction, "fitted")
        h_f, sig_f, ok2 = solve(s2)
        print("  (a) reversed root phi9 %.4f (converged %s); split-weight root phi9 %.4f (converged %s)" % (
            phi9(s, h_r, sig_r)[0], ok, phi9(s2, h_f, sig_f)[0], ok2))
        h0 = s.h.copy()
        starts = (("solver's", h0, None), ("split-weight solution", h_f, sig_f), ("sigma 0", h0, np.zeros(n)),
                  ("h x 1.1", 1.1 * h0, None), ("h x 0.9", 0.9 * h0, None),
                  ("split-weight h, divided sigma", h_f, s._sigma_dcm(h_f, s.z_f - s.z_t, s.b)))
        for tag, hs, ss in starts:
            ss = s._sigma_start(hs) if ss is None else ss
            phi_start = phi9(s, hs, ss)[0]
            h, sig, ok = s._flow_once_two(hs.copy(), ss.copy(), tol=1e-9, max_iter=200)
            print("      from %-30s (phi9 at start %7.3f): converged %-5s it %3d phi9 %.4f  max|h - h_rev| %.2e" % (
                tag, phi_start, ok, s.last_flow_iterations, phi9(s, h, sig)[0], np.max(np.abs(h - h_r))))
        print("  (b) continuation in base level, each from the last:")
        net, s = prepare(junction, None, 0.5)
        h, sig, ok = solve(s)
        zbl0 = None
        for k in range(11):
            rise = 0.5 + 0.05 * k
            net, s = prepare(junction, None, rise)
            h, sig, ok = s._flow_once_two(h.copy(), sig.copy(), tol=1e-9, max_iter=200)
            f, p = phi9(s, h, sig)
            ws = s.z_t + h
            print("      +%.2f m: converged %-5s phi9 %7.4f Q_c9 %+8.3f ws9 - ws10 %+.4f m | phi 5-9 %s" % (
                rise, ok, f, p["Qc"][9], ws[9] - ws[10], np.array2string(p["Qf"][5:10] / s._Qn[5:10], precision=3)),
                flush=True)
        print("  (c) the floodplain across the creek's last reach, at +1.0 m:")
        for tag, (ss_, hh, sg) in (("reversed (split None)", (prepare(junction, None)[1], h_r, sig_r)),
                                   ("split weight", (prepare(junction, "fitted")[1], h_f, sig_f))):
            f, p = phi9(ss_, hh, sg)
            Lf9, Lf10 = ss_.z_t[9] + p["lf"][9], ss_.z_t[10] + p["lf"][10]
            ws10 = ss_.z_t[10] + hh[10]
            line = "      %-22s floodplain energy at 9 %.4f, trunk ws at 10 %.4f (difference %+.4f m)" % (
                tag, Lf9, ws10, Lf9 - ws10)
            if junction == "energy":
                w = ss_._q_share.copy()
                terms = []
                for keep in (9, 4):
                    other = 4 if keep == 9 else 9
                    ss_._q_share[:] = w
                    ss_._q_share[other] = 0.0
                    G = ss_._energy_rows_two(ss_.z_t, ss_.z_f, hh, sg, ss_.b)[0]
                    terms.append((w[keep], G[n + 10]))
                ss_._q_share[:] = w
                line += ("\n      %22s Gf[10] = w_creek x %+.5f m (w %.4f) + w_trib x %+.5f m (w %.4f): the creek's "
                         "floodplain row alone is off by %+.4f m" % (
                             "", terms[0][1] / terms[0][0], terms[0][0], terms[1][1] / terms[1][0], terms[1][0],
                             terms[0][1] / terms[0][0]))
            print(line, flush=True)
