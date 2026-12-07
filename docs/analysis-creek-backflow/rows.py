"""
Step 2: is the reversed creek (phi9 > 1) a solution of the rows as written, and what do the parts do?
The light Y (persist.py), flow_parts "two", no floor, friction_fit None (psi 1/2), base level +1.0 m;
split_weight None (the reversed cases) and "fitted" (the comparison), junction level and energy.
Newton is run by _flow_once_two directly, with the solve's settings (as solve_flow sets them).
Printed:
  - each row's residual at the solution (channel rows Gc, floodplain rows Gf) for nodes 5-10 and the max
    over all rows; the smallest singular value of the Jacobian (in h, sigma; scaled as Newton scales it);
  - per node 5-10: thalweg, bank top, depth over the banks y, water surface, the channel's energy level
    z_t + l_c and the floodplain's z_t + l_f, Q_c, Q_f, S_c, S_f, K_c, K_f;
  - the terms of the floodplain row of reach 8-9 and of the channel row of the creek's last reach.
Run: PYTHONPATH=../../src:../analysis-two-flow python rows.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
from persist import build, raise_bl

RISE = 1.0


def prepare(junction, split, rise=RISE):
    net, s = build(junction, split, None)
    raise_bl(net, s, rise)
    s._take_state()
    s._energy_floor, s._friction_fit, s._outlet_fit = None, None, False
    return net, s


def solve(s, h0=None, sig0=None, max_iter=200):
    h0 = s.h.copy() if h0 is None else h0
    sig0 = s._sigma_start(h0) if sig0 is None else sig0
    return s._flow_once_two(h0.copy(), sig0.copy(), tol=1e-9, max_iter=max_iter)


def report(s, h, sig):
    n = s._n
    H = s.z_f - s.z_t
    Hp = np.maximum(H, 0)
    G, J = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b, True)
    p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
    sc = np.concatenate([s._depth_scale(), s._sigma_scale()])
    sv = np.linalg.svd((J.toarray() * sc[None, :]))[1]
    print("    max |G| %.2e; smallest singular values of J (scaled) %s; condition %.2e" % (
        np.max(np.abs(G)), np.array2string(sv[-3:], precision=3), sv[0] / sv[-1]))
    print("    Gc 5-10 %s" % np.array2string(G[5:11], precision=1))
    print("    Gf 5-10 %s" % np.array2string(G[n + 5:n + 11], precision=1))
    print("    node  z_t      bank_top y       ws       zt+lc    zt+lf    Q_c       Q_f      S_c        S_f       K_c     K_f")
    for j in range(5, 11):
        print("    %4d %8.4f %8.4f %7.4f %8.4f %8.4f %8.4f %+9.3f %8.3f %+.3e %+.3e %7.1f %7.1f" % (
            j, s.z_t[j], s.z_f[j], h[j] - Hp[j], s.z_t[j] + h[j], s.z_t[j] + p["lc"][j], s.z_t[j] + p["lf"][j],
            p["Qc"][j], p["Qf"][j], p["Sc"][j], p["Sf"][j], p["K_c"][j], p["K_f"][j]))
    L = s._Ldown
    Lf = s.z_t + p["lf"]
    print("    floodplain row of reach 8-9: Lf8 - Lf9 = %.5f m; L (Sf8 + Sf9)/2 = %.5f m; Lf8 - Lf9 is "
          "the water-surface drop %.5f + the drop of the floodplain's velocity head %.5f" % (
              Lf[8] - Lf[9], L[8] * 0.5 * (p["Sf"][8] + p["Sf"][9]), h[8] + s.z_t[8] - h[9] - s.z_t[9],
              (p["lf"][8] - h[8]) - (p["lf"][9] - h[9])))
    Lc = s.z_t + p["lc"]
    print("    channel row of reach 8-9: Lc8 - Lc9 = %.5f m; L (Sc8 + Sc9)/2 = %.5f m" % (
        Lc[8] - Lc[9], L[8] * 0.5 * (p["Sc"][8] + p["Sc"][9])))
    return G, p


if __name__ == "__main__":
    print(__doc__)
    for junction in ("level", "energy"):
        for split in (None, "fitted"):
            net, s = prepare(junction, split)
            h, sig, ok = solve(s)
            print("\njunction %s, split_weight %s: converged %s in %d iterations" % (
                junction, split, ok, s.last_flow_iterations))
            report(s, h, sig)
            np.save("sol_%s_%s.npy" % (junction, split), np.concatenate([h, sig]))
