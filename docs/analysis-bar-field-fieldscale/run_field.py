"""Steady shallow-water flow over a FIELD-SCALE bar field with ANUGA. Adapted from the laboratory agent's
docs/analysis-bar-field/run_anuga.py (version 2026-12-07 01:23:29; copy kept as run_anuga_lab_copy.py):
same mesh type, flow algorithm, inlet operator, friction conversion, convergence printout and output
format. CHANGED for the field (field flow is SUBCRITICAL, Froude about 0.7, so the lab's free outlet
does not apply): a plane-bed run-out and a set-stage outlet; a wet initial condition; hmin.

Run: /home/awickert/anaconda3/envs/anuga/bin/python -I run_field.py --tag NAME --Q 200 [--m 2 --L 400
        --Hr 1.0 --Sm 0.04 --dx 4 --tend 4000 --nL 3]
Output: runs/NAME.npz (centroid fields of the last four outputs; small) and runs/NAME.log.

GEOMETRY: fieldbars.field_bed (bars over x 0 to nL L, faded out beyond, plane bed to the outlet at
  x = nL L + RUN, RUN = 0.6 L); y 0 to W = m W_ROW. Reflective walls at y = 0, W and at x = 0.
MESH: anuga.rectangular_cross_domain, square cells of side dx, 4 triangles each.
INFLOW: anuga.Inlet_operator, discharge Q, on a line across the whole belt at x = 2 dx.
OUTFLOW: Transmissive_n_momentum_zero_t_momentum_set_stage_boundary at x = Lx with stage = plane bed +
  h_n, h_n the Manning-Strickler normal depth of a plane bed of width W carrying Q (exact on the plane
  run-out; PROPOSED).
FRICTION: Manning n = k_s^(1/6) / (8.1 sqrt(g)), k_s = 6.8 D, D = 0.045 m (scale.py).
WET/DRY: minimum allowed height hmin = 1e-3 m (ANUGA's default; 0.02 D, 0.1 % of the threshold depth).
INITIAL: stage = max(bed, plane + h_n): every low cell under the normal depth of the plane.
ALGORITHM: 'DE0', as the laboratory agent's.
CONVERGENCE printed at each output (as the lab script): water volume; discharge through sections at
  1/4, 1/2, 3/4 of the bar field and 3 dx above the outlet; depth change between outputs; ANUGA's mass
  balance (inlet rate, boundary rate, imbalance).
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anuga  # noqa: E402
import fieldbars as fb  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--tag", required=True)
ap.add_argument("--Q", type=float, default=200.0)
ap.add_argument("--m", type=int, default=2)
ap.add_argument("--L", type=float, default=400.0)
ap.add_argument("--Hr", type=float, default=1.0, help="bar relief / threshold depth")
ap.add_argument("--Sm", type=float, default=0.04, help="margin cross slope")
ap.add_argument("--bf", type=float, default=0.708, help="bar half-width / row spacing")
ap.add_argument("--bed", default="bars", help="bars or thread")
ap.add_argument("--bt", type=float, default=56.0, help="thread width at half depth [m] (bed thread)")
ap.add_argument("--dx", type=float, default=4.0)
ap.add_argument("--tend", type=float, default=4000.0)
ap.add_argument("--yield_", type=float, default=250.0)
ap.add_argument("--nL", type=float, default=3.0)
ap.add_argument("--hmin", type=float, default=1e-3)
a = ap.parse_args()

os.makedirs("runs", exist_ok=True)
log = open(os.path.join("runs", a.tag + ".log"), "w")


def say(*s):
    t = " ".join(str(v) for v in s)
    print(t)
    log.write(t + "\n")
    log.flush()


say(__doc__)
say("anuga version", anuga.__version__)
say("ARGS", vars(a))
D, g = 0.045, 9.81
ks = 6.8 * D
n_man = ks ** (1 / 6) / (8.1 * np.sqrt(g))
if a.bed == "thread":
    P = fb.thread_params(b=a.bt, H_over_ht=a.Hr, S_MARGIN=a.Sm, L=a.L)
else:
    P = fb.field_params(m=a.m, L=a.L, H_over_ht=a.Hr, S_MARGIN=a.Sm, b_frac=a.bf)
say("bar parameters:", P)
RUN = 0.6 * P["L"]
Lx, Ly = a.nL * P["L"] + RUN, P["W"]
S = P["S_V"]
q_w = a.Q / Ly
# normal depth of the plane bed: q = 8.1 (h/ks)^(1/6) sqrt(g S) h^(3/2)
h_n = (q_w / (8.1 * ks ** (-1 / 6) * np.sqrt(g * S))) ** (1 / (5 / 3))
if a.bed == "thread":
    # normal-flow stage of the straight outlet section (Manning-Strickler, local depth; bisection)
    yy = np.linspace(0.25, Ly - 0.25, 801)
    zz = fb.field_bed(np.full_like(yy, Lx - 0.5 * a.dx), yy, P, a.nL)[0] + S * (Lx - 0.5 * a.dx)
    lo, hi = zz.min(), zz.min() + 5.0
    for _ in range(60):
        eta = 0.5 * (lo + hi)
        hh = np.maximum(eta - zz, 0)
        qq = np.sum(8.1 * ks ** (-1 / 6) * np.sqrt(g * S) * hh ** (5 / 3)) * (yy[1] - yy[0])
        lo, hi = (eta, hi) if qq < a.Q else (lo, eta)
    h_n = eta   # stage above the bar-top (plane) surface of the outlet section
say("D %.3f m, k_s %.3f m, n %.4f; Q %.1f m3/s; W %.0f m; outlet normal stage above the plane: %.3f m (q_w over W %.3f m2/s)" % (
    D, ks, n_man, a.Q, Ly, h_n, q_w))

nx, ny = int(round(Lx / a.dx)), int(round(Ly / a.dx))
domain = anuga.rectangular_cross_domain(nx, ny, len1=Lx, len2=Ly)
say("mesh: %d x %d cells of %.3g m, %d triangles; domain %.1f x %.1f m; run-out from x = %.1f m" % (
    nx, ny, a.dx, domain.number_of_elements, Lx, Ly, a.nL * P["L"]))
domain.set_name(a.tag)
domain.set_datadir("runs")
domain.set_flow_algorithm("DE0")
domain.set_minimum_allowed_height(a.hmin)
domain.set_minimum_storable_height(a.hmin / 10)
domain.set_store(False)


def zfun(x, y):
    return fb.field_bed(x, y, P, a.nL)[0]


domain.set_quantity("elevation", zfun, location="centroids")
domain.set_quantity("friction", n_man, location="centroids")


def stage0(x, y):
    return np.maximum(zfun(x, y), -S * x + h_n)


domain.set_quantity("stage", stage0, location="centroids")
Br = anuga.Reflective_boundary(domain)
stage_out = -S * Lx + h_n
Bo = anuga.Transmissive_n_momentum_zero_t_momentum_set_stage_boundary(domain, function=lambda t: stage_out)
domain.set_boundary({"left": Br, "right": Bo, "top": Br, "bottom": Br})
xin = 2 * a.dx
anuga.Inlet_operator(domain, [[xin, 0.0], [xin, Ly]], a.Q)
say("inlet line x = %.1f m; outlet stage %.4f m (plane bed %.4f + h_n)" % (xin, stage_out, -S * Lx))

xs_list = [f * a.nL * P["L"] + 0.37 * a.dx for f in (0.25, 0.5, 0.75)] + [Lx - 2.63 * a.dx]
cent = domain.centroid_coordinates
snaps = []
h_prev = None
t0 = time.time()
V0 = domain.get_water_volume()
prev = (0.0, 0.0, 0.0)
for t in domain.evolve(yieldstep=a.yield_, finaltime=a.tend):
    st = domain.quantities["stage"].centroid_values.copy()
    el = domain.quantities["elevation"].centroid_values
    xm = domain.quantities["xmomentum"].centroid_values.copy()
    ym = domain.quantities["ymomentum"].centroid_values.copy()
    h = np.maximum(st - el, 0)
    flows = [domain.get_flow_through_cross_section([[xs, 1e-4 * Ly], [xs, Ly * (1 - 1e-4)]]) for xs in xs_list]
    vol = domain.get_water_volume()
    wet = h > 0.01
    if h_prev is not None:
        dh = np.abs(h - h_prev)[wet | (h_prev > 0.01)]
        dtxt = "dh max %.3g mean %.3g m" % (dh.max(), dh.mean())
    else:
        dtxt = ""
    h_prev = h
    fsi, bfi = domain.get_fractional_step_volume_integral(), domain.get_boundary_flux_integral()
    if t > prev[0]:
        rin, rbd = (fsi - prev[1]) / (t - prev[0]), (bfi - prev[2]) / (t - prev[0])
    else:
        rin = rbd = 0.0
    prev = (t, fsi, bfi)
    say("t %7.0f s (wall %6.1f s) vol %.6g m3  Q(x=1/4,1/2,3/4,out) %s / Q_in %.4g  inlet rate %.4g boundary rate %.4g imbalance %.3g m3  wet %.3f  %s" % (
        t, time.time() - t0, vol, " ".join("%.4g" % f for f in flows), a.Q, rin, rbd, vol - V0 - fsi - bfi, wet.mean(), dtxt))
    snaps.append((t, h.astype(np.float32), xm.astype(np.float32), ym.astype(np.float32), flows, vol))

np.savez_compressed(os.path.join("runs", a.tag + ".npz"),
                    x=cent[:, 0], y=cent[:, 1], z=el, n=n_man, Q=a.Q, D=D, ks=ks, hmin=a.hmin, dx=a.dx,
                    scale=1.0, bed="field", t=np.array([s[0] for s in snaps]),
                    h=np.array([s[1] for s in snaps[-4:]]), uh=np.array([s[2] for s in snaps[-4:]]),
                    vh=np.array([s[3] for s in snaps[-4:]]), flows=np.array([s[4] for s in snaps]),
                    vol=np.array([s[5] for s in snaps]), xs=np.array(xs_list), Lx=Lx, Ly=Ly, x0=0.0, y0=0.0,
                    P=np.array([P], dtype=object), nL=a.nL, h_n=h_n)
say("saved runs/%s.npz; wall time %.1f s" % (a.tag, time.time() - t0))
