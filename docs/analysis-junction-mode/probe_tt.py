"""Where the thalweg's positive self-rate comes from: single reach (relief off) at its steady
state; raise z_t at node j by dz, re-solve the flow (one part of 1e-7 yr), and print the change
of the depth, the cell sections and the face loads around j."""
import numpy as np
from jm import solver_single, state, make_part, YR
s = solver_single(0.0)
n = s._n
st = state(s)
closed = np.zeros(n, bool)
part = make_part(s, closed)
j, dz = 15, 1e-4
out = {}
for sgn in (+1, -1):
    y = dict(st); y["z_t"] = st["z_t"].copy(); y["z_t"][j] += sgn * dz
    zt, zf, b, h, ok, norm = part(y, 1e-7 * YR)
    H = zf - zt
    sec = s._section(h, H, b)
    sf, _ = s._faces(h, H, b, sec, s._face_slope(zt, sec))
    out[sgn] = dict(h=h, ws=zt + h, Rc=sec["Rc"], Sc=sec["S_channel"], Qc_cell=sec["Qc"], Qf_cell=sec["Qf"],
                    Qc_face=sf["Qc"], Qf_face=sf["Qf"], tau=sec["Rc"] * sec["S_channel"], zf=zf, b=b)
sec0 = s._section(st["h"], st["z_f"] - st["z_t"], st["b"])
print("steady: h %.4f H %.4f b %.2f Qc %.5g Qf %.5g m3/s, Rc %.4f S_c %.4g" % (
    st["h"][j], (st["z_f"] - st["z_t"])[j], st["b"][j], sec0["Qc"][j], sec0["Qf"][j], sec0["Rc"][j], sec0["S_channel"][j]))
for k in out[1]:
    d = (out[1][k] - out[-1][k]) / (2 * dz)
    print("d %-8s / dz_t[%d], nodes %d..%d: %s" % (k, j, j - 2, j + 2, np.array2string(d[j - 2:j + 3], precision=4)))
