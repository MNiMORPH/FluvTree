import numpy as np, warnings
warnings.simplefilter("ignore")
import sys; sys.path.insert(0, "../analysis-creek-backflow")
from rows import prepare, solve
for junction in ("level", "energy"):
    for split in (None, "fitted"):
        net, s = prepare(junction, split)
        h, sig, ok = solve(s)
        H = s.z_f - s.z_t; Hp = np.maximum(H, 0)
        for (u, hL, tag) in ((9, h[10], "junction sect of 9 at h10"), (s._out, float(s.water_level) - (s.z_bl - Hp[s._out]), "outlet sect")):
            g = s._geometry_two(np.array([hL]), Hp[u:u+1], s.b[u:u+1], s._Bn[u:u+1])
            c = g["g2"][0] / (2 * s.g)
            Kt = g["K_c"][0] + g["K_f"][0]
            print(junction, split, ok, tag, "hL %.3f Hp %.3f c %.2f a %.1f K_f %.0f K_c %.0f sig_dcm %.3e" % (hL, Hp[u], c, 0.5 * s._Ldown[u], g["K_f"][0], g["K_c"][0], s._Qn[u] / Kt))
