"""Does a root of the new rows exist? Homotopy tau 0 -> 1: the channel's row ends on the section at the
split (1 - tau) s_dcm + tau s_v (tau 0: the old rows, plus the floodplain's level row for s_v alone)."""
import numpy as np, warnings, sys
warnings.simplefilter("ignore")
import measure as M
from scipy.optimize import root
case = sys.argv[1]; rise = float(sys.argv[2]); fit = None if sys.argv[3] == "None" else 10/3
s = M.make(case, rise, None, None, False)
o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
h0, sg0 = o["h"].copy(), s._sig_trial.copy()
s._floodplain_level_row = True
s._energy_floor, s._friction_fit, s._outlet_fit = None, fit, fit is not None
n = s._n; ends = s._level_ends_two()
sc = np.concatenate([s._depth_scale(), s._sigma_scale(), s._sigma_scale()[ends]])
orig = type(s)._felt_two
tau = [0.0]
def felt(self, hL, Hp, b, Q, B, floor=None, sig=None):
    if sig is None:
        return orig(self, hL, Hp, b, Q, B, floor)
    G = self._geometry_two(hL, Hp, b, B); Kt = G["K_c"] + G["K_f"]
    dcm = np.where((Q > 0) & (Kt > 0), Q / np.where(Kt > 0, Kt, 1.0), 0.0)
    return orig(self, hL, Hp, b, Q, B, floor, sig=(1 - tau[0]) * dcm + tau[0] * np.asarray(sig))
s._felt_two = felt.__get__(s)
x = np.concatenate([h0, sg0, s._level_start_two(h0, sg0)])
f = lambda y: s._energy_rows_two(s.z_t, s.z_f, (y*sc)[:n], (y*sc)[n:], s.b)[0]
for T in np.linspace(0, 1, 41):
    tau[0] = T
    r = root(f, x / sc, method="hybr", options=dict(xtol=1e-12))
    g = np.max(np.abs(f(r.x)))
    if g > 1e-8:
        print("tau %.3f: no root found (max|G| %.2e)" % (T, g)); break
    x = r.x * sc
    p = s._parts_two(x[:n], x[n:2*n], np.maximum(s.z_f-s.z_t, 0), s.b, s._Qn, s._Bn)
    phi = p["Qf"]/s._Qn
    if abs(T * 40 - round(T * 40)) < 1e-9 and round(T*40) % 5 == 0:
        print("tau %.3f max|G| %.1e phi_end %s sv %s ws_end-lvl %+.4f minQc %+.3f" % (T, g, np.array2string(phi[ends], precision=3), np.array2string(x[2*n:], precision=3), s.z_t[s._out] + x[s._out] - float(s.water_level), p["Qc"].min()), flush=True)
