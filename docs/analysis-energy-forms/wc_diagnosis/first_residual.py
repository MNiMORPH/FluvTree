"""At an accepted state, before any Newton step: what the width equation alone
does to the widths for the step about to be tried (the width follows h and H at
every trial state, _reduced), and what that does to the face loads.
Args: state.npz.  Run: timeout 60 python first_residual.py state_wc_law_k0_y2_s12.npz"""
import sys
import numpy as np
from common import make, restore, YR
s = make(); st = np.load(sys.argv[1]); dt = restore(s, st); n = s._n; NC = 5
H = s.z_f - s.z_t
b1 = s._width(s.h, H, s.b.copy(), s.b, dt)
print("input %s; dt %.5g yr; width law options: _width_relaxed %s, _width_substeps %s, _narrowing_explicit %s" % (sys.argv[1], dt / YR, s._width_relaxed, s._width_substeps, s._narrowing_explicit))
c_B = dt / ((1 - s.lambda_p) * s._Bn * s._Lcell)
for name, b in (("widths of the accepted state", s.b), ("widths after _width for this step, same h and H", b1)):
    q = s._section(s.h, H, b); sf, _ = s._faces(s.h, H, b, q, s._face_slope(s.z_t, q))
    out = sf["Qc"] + sf["Qf"]; inn = np.r_[s._supply[0], out[:-1]]
    print("\n%s\ncell |  H [m]      b [m]      2H [m]   | own Qc+Qf  | face Qc    face Qf   | face/own | c_B (out - in) [m]" % name)
    for j in range(NC):
        print("%3d  | %.6f %10.5f %.6f | %.3e | %.3e %.3e | %8.3f | %+.3e" % (j, H[j], b[j], 2 * H[j], q["Qc"][j] + q["Qf"][j], sf["Qc"][j], sf["Qf"][j], out[j] / (q["Qc"][j] + q["Qf"][j]), c_B[j] * (out[j] - inn[j])))
    if b is b1:
        print("ratio factor of the width in the face below cell 1 at kappa 0, (b_2 / b_0)^(1/4): %.3f" % (b[2] / b[0]) ** 0.25)
res = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), (s.z_t, s.z_f, s.b), dt, False)[0]
print("\nwhole-cell residual of the solver at this state, cells 0..4 [m]: " + " ".join("%+.3e" % v for v in res[:NC]))
