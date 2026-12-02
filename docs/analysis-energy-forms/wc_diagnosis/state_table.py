"""Head cells of a saved state (state_*.npz, the accepted state before a solve):
sections, the quantities carried to the faces, and the face loads; and the
residual of the step about to be tried, at that state.
Args: state.npz [law rule kappa] [ncells].  Run: timeout 60 python state_table.py state_wc_law_k0_y2_s12.npz"""
import sys
import numpy as np
from common import make, restore, YR
f = sys.argv[1]
law, rule, kappa = (sys.argv[2], sys.argv[3], float(sys.argv[4])) if len(sys.argv) > 4 else ("wilcock_crowe", "law", 0.0)
NC = int(sys.argv[5]) if len(sys.argv) > 5 else 9
def table(s, zt, zf, h, b, NC=NC, tr=0.036):
    c = s.closure; n = s._n; H = zf - zt; q = s._section(h, H, b)
    sf, _ = s._faces(h, H, b, q, s._face_slope(zt, q))
    tau = q["Rc"] * q["S_channel"] / (c.R * c.D); over = h - np.maximum(H, 0)
    ka = s._face_kappa; wa = np.full(n, 0.5 * (1 - ka)); wb = np.full(n, 0.5 * (1 + ka)); wa[0], wb[0] = 0.0, 1.0
    up = np.r_[0, np.arange(n - 1)]; dn = np.r_[np.arange(1, n), n - 1]
    car = lambda x: x * (x / x[up]) ** (0.5 * wa) * (x[dn] / x) ** (0.5 * wb)
    tauF = car(q["Rc"]) * car(q["S_channel"]) / (c.R * c.D)
    yF = over + 0.5 * (wa * (over - over[up]) + wb * (over[dn] - over))
    print("phi = Shields stress / reference stress %.3f (Wilcock and Crowe: branches meet at 1.35); over = h - H [m]; yF = floodplain depth carried to the face [m]; _F = at the face below the cell (my recomputation of the carried arguments; loads are the solver's own _faces)" % tr)
    print("cell |    h       H        b     over  |  Rc     S_ch    phi  | phi_F   yF    | Qc cell   Qf cell  | Qc face   Qf face  | (face)/(own)")
    for j in range(NC):
        print("%3d  | %.4f %.4f %8.3f %+.4f | %.4f %.5f %.4f | %.4f %+.4f | %.3e %.3e | %.3e %.3e | %.4f" % (
            j, h[j], H[j], b[j], over[j], q["Rc"][j], q["S_channel"][j], tau[j] / tr, tauF[j] / tr, yF[j], q["Qc"][j], q["Qf"][j],
            sf["Qc"][j], sf["Qf"][j], (sf["Qc"][j] + sf["Qf"][j]) / (q["Qc"][j] + q["Qf"][j])))
    return q, sf
if __name__ == "__main__":
    s = make(law, rule, kappa); st = np.load(f); dt = restore(s, st); n = s._n
    print("input %s; law %s face %s kappa %g; step about to be tried %.5g yr; supply %.4e m3/s" % (f, law, rule, kappa, dt / YR, s._supply[0]))
    table(s, s.z_t, s.z_f, s.h, s.b)
    res = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), (s.z_t, s.z_f, s.b), dt, False)[0]
    print("residual of that step at this state [m], cells 0..%d:" % (NC - 1))
    for nm, blk in zip("TFG", range(3)): print("  %s: " % nm + " ".join("%+.2e" % v for v in res[blk * n: blk * n + NC]))
