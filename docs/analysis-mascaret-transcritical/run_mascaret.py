"""MASCARET's transcritical kernel (explicit finite volumes, code 3) marched to a
steady state over the three fixed beds of docs/analysis-partial-inertia/fixed_bed.py,
through TelApy (conda env `mascaret`, TELEMAC-MASCARET v9.1.1).

Channel: rectangular, b = 100 m, walls 30 m high, Q = 100 m3/s.  Thalweg as in
`fixed_bed.make`: z = Sd (L - xb) + Su (xb - x) above the break xb = L / 2,
z = Sd (L - x) below it; three MASCARET profiles (x = 0, xb, L), sections every
`dx` m between them.
Friction: Strickler K = g**0.5 / (0.17 D**(1/6)) with g = 9.805, D = 0.03 m (the
value of GravelClosure._resistance_coefficient), and MASCARET's option
conservFrotVertical = false, which leaves the vertical walls out of the wetted
perimeter, so that R = h as in FluvTree's wide-channel form.
Boundaries: upstream, Q (type 1) where the inflow is subcritical ("break"), Q and
the level of normal depth (type 8) where it is supercritical ("uniform", "jump");
downstream, free outflow (type 6) where the outflow is supercritical ("uniform",
"break"), the level of normal depth (type 2) for "jump".
Start: each node at the normal depth of its own reach (times START_FACTOR).
Steadiness: marched in chunks of a quarter of a transit time (length over the
slower normal velocity) until the largest change of depth over a chunk has been
below TOL = 1e-7 m for N_QUIET = 12 chunks in a row (three transit times), or
MAX_CHUNKS = 60 chunks have been marched; "steady" is the first of these.
(A single quiet chunk is not enough: the 20-km "break" runs fall quiet and then
jump again.)  Each chunk is logged in progress_<tag>.txt.
Stored profile ("depth"): the state at the end of the QUIETEST chunk (smallest
largest-change of depth over the chunk); "depth_last" is the state at the end
of the run.  For a steady run the two are the same to TOL.

Run: conda run -n mascaret python run_mascaret.py <bed> <length m> <dx m> [start factor] [courant]
Writes mascaret_<bed>_<length>_dx<dx>[_s<factor>][_c<courant>].json"""
import json, os, shutil, sys, time
import numpy as np
from telapy.api.masc import Mascaret

Q, b, BANK, G_REF, D = 100.0, 100.0, 30.0, 9.805, 0.03
K = G_REF ** 0.5 / (0.17 * D ** (1 / 6.0))
BEDS = {"uniform": (0.02, 0.02), "break": (0.002, 0.02), "jump": (0.02, 0.002)}
DZ_PLANIM, N_PLANIM = 0.005, 801          # tabulation of the section: 4 m of level
if os.environ.get('DZ_PLANIM'):           # a finer or coarser tabulation, same 4 m; tag _p<step in mm>
    DZ_PLANIM = float(os.environ['DZ_PLANIM']); N_PLANIM = int(round(4.0 / DZ_PLANIM)) + 1
TOL, CHUNK_TRANSITS, N_QUIET, MAX_CHUNKS = 1e-7, 0.25, 12, 60

bed, length, dx = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
factor = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
courant = float(sys.argv[5]) if len(sys.argv) > 5 else 0.8
Su, Sd = BEDS[bed]
xb = 0.5 * length
zt_of = lambda xx: np.where(xx < xb, Sd * (length - xb) + Su * (xb - xx), Sd * (length - xx))
hn = lambda S: (Q / (K * b * S ** 0.5)) ** 0.6     # normal depth, R = h
hn_u, hn_d = hn(Su), hn(Sd)
hc_masc = (Q * Q / (b * b * 9.81)) ** (1 / 3.0)    # MASCARET's g is 9.81 (m_parametre_c.f90)
sup_in, sup_out = hn_u < hc_masc, hn_d < hc_masc

tag = f"{bed}_{int(length)}_dx{dx:g}" + (f"_s{factor:g}" if factor != 1.0 else "") + (f"_c{courant:g}" if courant != 0.8 else "") + (f"_p{DZ_PLANIM * 1000:g}" if DZ_PLANIM != 0.005 else "")
here = os.path.dirname(os.path.abspath(__file__))
wd = os.path.join(here, "work_" + tag); shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
with open(f"{wd}/geometrie", "w") as f:
    for name, x in (("AMONT", 0.0), ("RUPTURE", xb), ("AVAL", length)):
        zt = float(zt_of(np.array(x)))
        f.write(f"PROFIL Bief_1 {name} {x:.1f}\n")
        for y, z in ((0, zt + BANK), (0, zt), (b, zt), (b, zt + BANK)):
            f.write(f"{y:.3f} {z:.6f} B\n")
T_END = 1e9
z_in, z_out = float(zt_of(np.array(0.0))) + hn_u, hn_d
open(f"{wd}/amont.loi", "w").write(
    f"# amont\n# Temps (s) Cote Debit\n S\n 0.0 {z_in:.8f} {Q}\n {T_END} {z_in:.8f} {Q}\n" if sup_in
    else f"# amont\n# Temps (s) Debit\n S\n 0.0 {Q}\n {T_END} {Q}\n")
open(f"{wd}/aval.loi", "w").write(f"# aval\n# Temps (s) Cote\n S\n 0.0 {z_out:.8f}\n {T_END} {z_out:.8f}\n")
up_type, up_law = (8, 3) if sup_in else (1, 1)
dn_type = 6 if sup_out else 2
x = open(os.path.join(here, "..", "analysis-mascaret-check", "sarap_template.xcas")).read()
for a, bb in (("<versionCode>3</versionCode>\n      <code>1</code>", "<versionCode>3</versionCode>\n      <code>3</code>"),
              ("<abscFin>4990.0</abscFin>", f"<abscFin>{length:.1f}</abscFin>"),
              ("<absFinZone>4990.0</absFinZone>", f"<absFinZone>{length:.1f}</absFinZone>"),
              ("<coefLitMin>90.0</coefLitMin>", f"<coefLitMin>{K:.10f}</coefLitMin>"),
              ("<coefLitMaj>20.0</coefLitMaj>", f"<coefLitMaj>{K:.10f}</coefLitMaj>"),
              ("<nbPas>101</nbPas>", f"<nbPas>{N_PLANIM}</nbPas>"), ("<valeursPas>0.1</valeursPas>", f"<valeursPas>{DZ_PLANIM}</valeursPas>"),
              ("<numDerProf>2</numDerProf>", "<numDerProf>3</numDerProf>"),
              ("<nbPlages>1</nbPlages>", "<nbPlages>2</nbPlages>"),
              ("<num1erProfPlage>1</num1erProfPlage>", "<num1erProfPlage>1 2</num1erProfPlage>"),
              ("<numDerProfPlage>2</numDerProfPlage>", "<numDerProfPlage>2 3</numDerProfPlage>"),
              ("<pasEspacePlage>10.0</pasEspacePlage>", f"<pasEspacePlage>{dx} {dx}</pasEspacePlage>"),
              ("<typeCond>1 2</typeCond>", f"<typeCond>{up_type} {dn_type}</typeCond>"),
              ("<nom>loi_1_hydrogramme</nom>\n          <type>1</type>", f"<nom>loi_1_amont</nom>\n          <type>{up_law}</type>"),
              ("<fichier>hydrogramme.loi</fichier>", "<fichier>amont.loi</fichier>"),
              ("<fichier>limnigramme.loi</fichier>", "<fichier>aval.loi</fichier>"),
              ("<pasTempsVar>false</pasTempsVar>", "<pasTempsVar>true</pasTempsVar>"),
              ("<nbCourant>0.8</nbCourant>", f"<nbCourant>{courant}</nbCourant>"),
              ("<tempsMax>1.0</tempsMax>", f"<tempsMax>{T_END}</tempsMax>"),
              ("<critereArret>2</critereArret>", "<critereArret>1</critereArret>")):
    assert x.count(a) == 1, a
    x = x.replace(a, bb)
open(f"{wd}/masc.xcas", "w").write(x)
os.chdir(wd)
m = Mascaret(log_level='ERROR'); m.create_mascaret(iprint=0)
m.import_model(['masc.xcas', 'geometrie', 'amont.loi', 'aval.loi', 'masc.lis', 'masc_ecr.opt'],
               ['xcas', 'geo', 'loi', 'loi', 'listing', 'res'])
n = m.get_var_size('Model.X')[0]
xm = np.array([m.get('Model.X', i) for i in range(n)])
zb = np.array([m.get('Model.Zbot', i) for i in range(n)])
h0 = factor * np.where(xm < xb, hn_u, hn_d)
m.init_hydro(list(zb + h0), [Q] * n)
u_c = Q / (b * min(hn_u, hn_d)) + (9.81 * max(hn_u, hn_d)) ** 0.5
dt0 = courant * dx / u_c
chunk = max(CHUNK_TRANSITS * length / (Q / (b * max(hn_u, hn_d))), 50 * dt0)
T_MAX = float(os.environ.get("T_MAX", MAX_CHUNKS * chunk))
t, wall, hist = 0.0, time.time(), []
open(os.path.join(here, 'progress_' + tag + '.txt'), 'w').write('# model time [s], largest change of depth over the chunk [m], x of that change [m], max |Q - 100| [m3/s], wall time [s]\n')
h_old = h0.copy(); best = (np.inf, 0.0, None, None)
while t < T_MAX:
    m.compute(t, t + chunk, dt0); t += chunk
    h = np.array([m.get('State.Z', i) for i in range(n)]) - zb
    q = np.array([m.get('State.Q', i) for i in range(n)])
    dh = float(np.abs(h - h_old).max()); x_dh = float(xm[np.argmax(np.abs(h - h_old))]); h_old = h
    hist.append((t, dh, float(np.abs(q - Q).max()), x_dh))
    if dh < best[0]:
        best = (dh, t, h.copy(), q.copy())
    open(os.path.join(here, 'progress_' + tag + '.txt'), 'a').write('%.0f %.3e %.0f %.3e %.1f\n' % (t, dh, x_dh, hist[-1][2], time.time() - wall))
    if len(hist) >= N_QUIET and max(v[1] for v in hist[-N_QUIET:]) < TOL:
        break
wall = time.time() - wall
dh_quiet = max(v[1] for v in hist[-N_QUIET:]); steady = dh_quiet < TOL
h_last, q_last = h, q
dh_best, t_best, h, q = best
cfl_final = float(((q / (b * h) + (9.81 * h) ** 0.5)).max() * (dt_last_probe := float(m.get('State.DT'))) / dx)
try:
    dt_last = float(m.get('State.DT'))
except Exception as e:
    dt_last = None
m.delete_mascaret(); os.chdir(here)
out = dict(bed=bed, length=length, dx=dx, x=xm.tolist(), z_bed=zb.tolist(), depth=h.tolist(), discharge=q.tolist(), depth_last=h_last.tolist(), discharge_last=q_last.tolist(),
           settings=dict(kernel="MASCARET transcritical (code 3), explicit, TELEMAC-MASCARET v9.1.1 via TelApy",
                         Q=Q, b=b, strickler_K=K, friction="Strickler, vertical walls not in the wetted perimeter (R = h)",
                         g_mascaret=9.81, g_reference=G_REF, slopes=[Su, Sd], x_break=xb,
                         normal_depths=[hn_u, hn_d], critical_depth_g981=hc_masc,
                         upstream_bc="Q and level of normal depth (type 8)" if sup_in else "Q (type 1)",
                         downstream_bc="free outflow (type 6)" if sup_out else "level of normal depth %.8f m (type 2)" % z_out,
                         start="normal depth of each node's reach times %g" % factor,
                         courant=courant, variable_time_step=True, courant_at_final_state_with_dt_last=cfl_final, dt_passed_s=dt0, dt_last_s=dt_last,
                         planim_step_m=DZ_PLANIM, planim_steps=N_PLANIM,
                         chunk_s=chunk, tol_m=TOL, model_time_s=t, steady=bool(steady), quiet_chunks_required=N_QUIET,
                         stored_profile_model_time_s=t_best, change_of_depth_over_the_stored_profiles_chunk_m=dh_best,
                         max_abs_depth_last_minus_depth_m=float(np.abs(h_last - h).max()),
                         largest_change_of_depth_per_chunk_over_the_last_12_chunks_m=dh_quiet, max_abs_Q_minus_100=float(np.abs(q - Q).max()),
                         wall_time_s=wall, sections=n, history_t_dh_dQ_xdh=hist))
json.dump(out, open(os.path.join(here, f"mascaret_{tag}.json"), "w"))
print(f"{tag}: {n} sections, K {K:.4f}, hn {hn_u:.6f} / {hn_d:.6f}, hc(9.81) {hc_masc:.6f}; model time {t:.0f} s in {len(hist)} chunks of {chunk:.0f} s, "
      f"largest change per chunk over the last 12 chunks {dh_quiet:.2e} m, steady {steady}, quietest chunk {dh_best:.2e} m at t = {t_best:.0f} s, max|Q-100| {np.abs(q - Q).max():.2e}, dt passed {dt0:.4f} s, dt last {dt_last}, wall {wall:.1f} s")
print("   Courant number (max (u + c) dt_last / dx) at the final state: %.3f" % cfl_final)
print("   depth at head %.6f, just above break %.6f, at break %.6f, outlet %.6f; min %.6f max %.6f"
      % (h[0], h[np.searchsorted(xm, xb) - 1], h[np.searchsorted(xm, xb)], h[-1], h.min(), h.max()))
