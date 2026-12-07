"""B0 (scratch): both parts' rows end on the level with the section split as the divided channel's;
the head's split dropped (each reach's floodplain row its own; under the energy junction each
tributary's own into the trunk's first node). Trapezoid (fit None, split None). FD Jacobian."""
import numpy as np, warnings, sys
warnings.simplefilter("ignore")
import measure as M

def rows_B0(s, h, sig):
    n = s._n
    s._floodplain_level_row = False
    G = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0].copy()
    H = s.z_f - s.z_t; Hp = np.maximum(H, 0)
    p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
    Lf = s.z_t + p["lf"]; L = s._Ldown; Sf = p["Sf"]
    inn = s._inn; dn = s._down[inn]
    level = s.junction == "level"
    trib = set(s._trib_end.tolist())
    reach = {}
    for i, d in zip(inn, dn):
        if level and i in trib: continue
        reach[i] = Lf[i] - Lf[d] - L[i] * 0.5 * (Sf[i] + Sf[d])
    ends = []
    if level:
        for t in s._trib_end:
            m = s._down[t]; ends.append((t, s.z_t[m], h[m]))
    o = s._out; ztb = s.z_bl - Hp[o]
    if not isinstance(s.water_level, str):
        ends.append((o, ztb, float(s.water_level) - ztb))
    endrow = {}
    for u, ztl, hL in ends:
        one = slice(u, u+1)
        v = s._felt_two(np.array([hL]), Hp[one], s.b[one], s._Qn[one], s._Bn[one])   # DCM split
        g = s._geometry_two(np.array([hL]), Hp[one], s.b[one], s._Bn[one])
        sv = s._Qn[u] / (g["K_c"][0] + g["K_f"][0])
        lfv = hL + g["g2"][0] * sv * sv / (2 * s.g)
        endrow[u] = Lf[u] - (ztl + lfv) - L[u] * 0.5 * (Sf[u] + sv * sv)
    # floodplain rows: every reach's own row placed at its upper node, every level end's at its node;
    # nodes left with nothing keep the old row (the head's split where no level drains them)
    Gf = G[n:].copy()
    Q_above = np.zeros(n); np.add.at(Q_above, s._down[inn], s._Qn[inn])
    for k in range(n):
        if k in reach: Gf[k] = reach[k]
        elif k in endrow: Gf[k] = endrow[k]
    return np.concatenate([G[:n], Gf])

def solve(s, h, sig, tol=1e-9, it=100, cond=False):
    n = s._n
    x = np.concatenate([h, sig])
    sc = np.concatenate([s._depth_scale(), s._sigma_scale()])
    F = lambda x: rows_B0(s, x[:n], x[n:])
    G = F(x); nrm = np.max(np.abs(G))
    def jac(x):
        J = np.zeros((2*n, 2*n))
        for c in range(2*n):
            d = 1e-7 * sc[c]
            xp, xm = x.copy(), x.copy(); xp[c] += d; xm[c] -= d
            J[:, c] = (F(xp) - F(xm)) / (2*d)
        return J
    k = 0
    for k in range(it):
        if nrm < tol: break
        J = jac(x)
        step = np.linalg.solve(J, -G)
        lam = 1.0
        for _ in range(30):
            x2 = x + lam*step
            if np.all(x2[:n] > 0):
                G2 = F(x2)
                if np.all(np.isfinite(G2)) and np.max(np.abs(G2)) < nrm: break
            lam *= 0.5
        else:
            break
        x, G, nrm = x2, G2, np.max(np.abs(G2))
    c = np.linalg.cond(jac(x) * sc[None, :]) if cond else np.nan
    return x[:n], x[n:], nrm < tol, k, c

def show(s, h, sig, ok, it, c, lvl):
    n = s._n
    p = s._parts_two(h, sig, np.maximum(s.z_f-s.z_t,0), s.b, s._Qn, s._Bn)
    phi = p["Qf"]/s._Qn; ws = s.z_t + h
    if n > 5:
        return "ok %s it %3d cond %.2e phi9 %.3f phi4 %.3f phi14 %.3f maxphi %.3f minQc %+.3f ws9-ws10 %+.4f ws14-lvl %+.4f phi 5-9 %s" % (
            ok, it, c, phi[9], phi[4], phi[-1], phi.max(), p["Qc"].min(), ws[9]-ws[10], ws[-1]-lvl, np.array2string(phi[5:10], precision=3))
    return "ok %s it %3d cond %.2e phi %s minQc %+.3f ws4-lvl %+.4f" % (ok, it, c, np.array2string(phi, precision=3), p["Qc"].min(), ws[4]-lvl)

if __name__ == "__main__":
    case = sys.argv[1]
    s = M.make(case, 0.0, None, None, False)
    s._energy_floor, s._friction_fit, s._outlet_fit = None, None, False
    lv0 = float(s.water_level)
    h = s.h.copy(); sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b)
    print("continuation")
    for k in range(21):
        rise = 0.05*k
        s.network.set_water_surface_bl(lv0 + rise)
        h, sig, ok, it, c = solve(s, h, sig, cond=True)
        print("  +%.2f %s" % (rise, show(s, h, sig, ok, it, c, lv0 + rise)), flush=True)
    print("from the solver's start and perturbed, +0.5, +0.75, +1.0")
    for rise in (0.5, 0.75, 1.0):
        s.network.set_water_surface_bl(lv0 + rise)
        h0 = s.h.copy(); kk = np.arange(s._n)
        for tag, hs in (("solver", h0), ("h*1.1", 1.1*h0), ("h*0.9", 0.9*h0), ("wavy", h0*(1+0.1*np.sin(kk+0.5)))):
            sg = s._sigma_dcm(hs, s.z_f - s.z_t, s.b)
            h1, s1, ok, it, c = solve(s, hs.copy(), sg)
            print("  +%.2f %-7s %s" % (rise, tag, show(s, h1, s1, ok, it, c, lv0 + rise)), flush=True)
        sg = 3*s._sigma_dcm(h0, s.z_f - s.z_t, s.b)
        h1, s1, ok, it, c = solve(s, h0.copy(), sg)
        print("  +%.2f %-7s %s" % (rise, "sig*3", show(s, h1, s1, ok, it, c, lv0 + rise)), flush=True)
