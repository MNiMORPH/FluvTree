"""Steady shallow-water flow over a bar field with ANUGA (version printed at run time).

Run: /home/awickert/anaconda3/envs/anuga/bin/python -I run_anuga.py --bed schematic --Q 95e-6 --ks 6.8 \
        --dx 0.005 --tend 60 --tag NAME   [--scale 100] [--hmin 1e-5] [--nL 3] [--init runs/OTHER.npz]
(--init: hot start from another run's last output, used for the mesh check on the finer mesh.)
Output: runs/NAME.npz (centroid fields at every output time; small) and runs/NAME.log (this printout).

GEOMETRY
  schematic: bars.bar_field with bars.LAB (or scaled by --scale, undistorted Froude scaling), domain
             x 0 to 3 L, y 0 to W; walls (reflective) at y = 0, W and at the upstream end.
  scan:      DEM ~/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif (read only), x 0.40 to 1.55 m,
             y 0.80 to 1.70 m (the valley and its walls); the DEM is smoothed by a Gaussian of
             sigma = dx / 2 (PROPOSED: removes 1-mm pixel noise below the mesh scale) and sampled at
             the triangle centroids; reflective edges except the downstream end.
MESH: anuga.rectangular_cross_domain, square cells of side dx, each cut into 4 triangles (triangle
  legs dx / sqrt(2), area dx^2 / 4).
INFLOW: anuga.Inlet_operator, discharge Q, on a line across the valley 2 dx inside the upstream edge
  (schematic: the whole width; scan: where the DEM column is within 15 mm of its lowest point,
  PROPOSED, i.e. the valley floor between the wall feet).
OUTFLOW: anuga.Transmissive_boundary at the downstream end (supercritical flow: nothing to set).
FRICTION: Manning n from Manning-Strickler. u = 8.1 (h/k_s)^(1/6) sqrt(g h S) is identical to
  Manning's u = h^(2/3) S^(1/2) / n with n = k_s^(1/6) / (8.1 sqrt(g)): the conversion holds at
  every depth (no 'typical depth' needed). k_s = KS_D * D, D = 144e-6 m (times --scale).
  ANUGA's friction term is g n^2 |u| u / h^(4/3) (depth-averaged momentum).
WET/DRY: domain.set_minimum_allowed_height(hmin): below hmin a cell's velocity is set to zero
  (default here 1e-5 m = 0.07 D at lab scale, PROPOSED; ANUGA's own default is 1e-3 m, which is
  a whole thread depth here). Minimum storable height hmin / 10.
ALGORITHM: ANUGA 'DE0' (default of the DE family, first order in time), CFL from ANUGA.
CONVERGENCE (printed at each output): water volume; discharge through cross-sections at 1/4, 1/2,
  3/4 of the length and 3 dx above the outlet (domain.get_flow_through_cross_section); the change
  of depth between outputs (max and mean over wet cells, wet = h > 10 hmin); MASS BALANCE from ANUGA's
  own integrals: inflow rate = change of the fractional-step (inlet) volume integral over the output
  interval / interval; boundary rate = the same for the boundary flux integral (negative = out);
  imbalance = volume - initial volume - (both integrals).
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anuga  # noqa: E402
import bars  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--bed", default="schematic")
ap.add_argument("--Q", type=float, default=95e-6)
ap.add_argument("--ks", type=float, default=6.8, help="k_s in grain diameters")
ap.add_argument("--dx", type=float, default=0.005)
ap.add_argument("--tend", type=float, default=60.0)
ap.add_argument("--yield_", type=float, default=5.0)
ap.add_argument("--scale", type=float, default=1.0)
ap.add_argument("--hmin", type=float, default=1e-5)
ap.add_argument("--nL", type=float, default=3.0, help="schematic length in wavelengths")
ap.add_argument("--init", default="", help="hot start: depth and momenta of the last output of this run (nearest centroid)")
ap.add_argument("--tag", required=True)
a = ap.parse_args()

os.makedirs("runs", exist_ok=True)
if os.path.exists(os.path.join("runs", "SKIP_" + a.tag)):   # lets a queued run be dropped while the queue runs
    sys.exit("skipped " + a.tag)
log = open(os.path.join("runs", a.tag + ".log"), "w")


def say(*s):
    t = " ".join(str(v) for v in s)
    print(t)
    log.write(t + "\n")
    log.flush()


say(__doc__)
say("anuga version", anuga.__version__)
say("ARGS", vars(a))
lam = a.scale
D = 144e-6 * lam
g = 9.81
ks = a.ks * D
n_man = ks ** (1 / 6) / (8.1 * np.sqrt(g))
Q = a.Q * lam ** 2.5 if lam != 1 else a.Q
say("D = %.4g m; k_s = %.4g m (%.1f D); Manning n = %.5f; Q = %.4g m3/s; hmin = %.3g m (x scale %g)" % (
    D, ks, a.ks, n_man, Q, a.hmin * lam, lam))

if a.bed == "schematic":
    P = bars.scaled(lam) if lam != 1 else dict(bars.LAB)
    say("bar parameters:", P)
    Lx, Ly = a.nL * P["L"], P["W"]
    x0, y0 = 0.0, 0.0

    def zfun(x, y):
        return bars.bar_field(x, y, P)
    inlet_y = (0.0, Ly)
else:
    import rasterio
    from scipy.ndimage import gaussian_filter
    from scipy.interpolate import RegularGridInterpolator
    DEM = "/home/awickert/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif"
    X0, X1, Y0, Y1 = 0.40, 1.55, 0.80, 1.70
    with rasterio.open(DEM) as src:
        z = src.read(1).astype(float)
        tr = src.transform
    p = tr.a
    xg = tr.c + p * (np.arange(z.shape[1]) + 0.5)
    yg = tr.f + tr.e * (np.arange(z.shape[0]) + 0.5)
    jx = np.where((xg >= X0 - 0.02) & (xg <= X1 + 0.02))[0]
    iy = np.sort(np.where((yg >= Y0 - 0.02) & (yg <= Y1 + 0.02))[0])[::-1]
    Z = gaussian_filter(z[np.ix_(iy, jx)], (a.dx / 2) / p)
    itp = RegularGridInterpolator((yg[iy], xg[jx]), Z, bounds_error=False, fill_value=None)
    say("DEM %s, window x %.2f-%.2f y %.2f-%.2f, Gaussian sigma %.1f mm" % (DEM, X0, X1, Y0, Y1, a.dx / 2 * 1e3))
    Lx, Ly = (X1 - X0) * lam, (Y1 - Y0) * lam
    x0, y0 = X0 * lam, Y0 * lam

    def zfun(x, y):
        return lam * itp(np.c_[(y + y0) / lam, (x + x0) / lam])
    col = Z[:, np.argmin(np.abs(xg[jx] - (X0 + 2 * a.dx)))]
    yy = yg[iy][col < col.min() + 0.015]
    inlet_y = ((yy.min() - Y0) * lam, (yy.max() - Y0) * lam)

nx, ny = int(round(Lx / (a.dx * lam))), int(round(Ly / (a.dx * lam)))
domain = anuga.rectangular_cross_domain(nx, ny, len1=Lx, len2=Ly)
say("mesh: %d x %d cells of %.4g m, %d triangles; domain %.3f x %.3f m (local coords; origin at x0=%.3f, y0=%.3f)" % (
    nx, ny, a.dx * lam, domain.number_of_elements, Lx, Ly, x0, y0))
domain.set_name(a.tag)
domain.set_datadir("runs")
domain.set_flow_algorithm("DE0")
domain.set_minimum_allowed_height(a.hmin * lam)
domain.set_minimum_storable_height(a.hmin * lam / 10)
domain.set_store(False)
domain.set_quantity("elevation", zfun, location="centroids")
domain.set_quantity("friction", n_man, location="centroids")
domain.set_quantity("stage", expression="elevation")
if a.init:
    from scipy.spatial import cKDTree
    di = np.load(a.init, allow_pickle=True)
    cc = domain.centroid_coordinates + np.array([x0, y0])
    _, k = cKDTree(np.c_[di["x"], di["y"]]).query(cc)
    el0 = domain.quantities["elevation"].centroid_values
    domain.set_quantity("stage", el0 + di["h"][-1][k], location="centroids")
    domain.set_quantity("xmomentum", di["uh"][-1][k], location="centroids")
    domain.set_quantity("ymomentum", di["vh"][-1][k], location="centroids")
    say("HOT START from %s (last output; nearest centroid)" % a.init)
Br = anuga.Reflective_boundary(domain)
Bt = anuga.Transmissive_boundary(domain)
domain.set_boundary({"left": Br, "right": Bt, "top": Br, "bottom": Br})
xin = 2 * a.dx * lam
anuga.Inlet_operator(domain, [[xin, inlet_y[0]], [xin, inlet_y[1]]], Q)
say("inlet line x = %.4f, y %.4f to %.4f (local)" % (xin, *inlet_y))

xs_list = [0.25 * Lx + 0.37 * a.dx * lam, 0.5 * Lx + 0.37 * a.dx * lam, 0.75 * Lx + 0.37 * a.dx * lam, Lx - 2.63 * a.dx * lam]  # off the mesh lines
cent = domain.centroid_coordinates
hm = a.hmin * lam
snaps = []
h_prev = None
t0 = time.time()
V0 = domain.get_water_volume()
prev = (0.0, 0.0, 0.0)
for t in domain.evolve(yieldstep=a.yield_ * np.sqrt(lam), finaltime=a.tend * np.sqrt(lam)):
    st = domain.quantities["stage"].centroid_values.copy()
    el = domain.quantities["elevation"].centroid_values
    xm = domain.quantities["xmomentum"].centroid_values.copy()
    ym = domain.quantities["ymomentum"].centroid_values.copy()
    h = np.maximum(st - el, 0)
    flows = [domain.get_flow_through_cross_section([[xs, 1e-4 * Ly], [xs, Ly * (1 - 1e-4)]]) for xs in xs_list]
    vol = domain.get_water_volume()
    wet = h > 10 * hm
    if h_prev is not None:
        dh = np.abs(h - h_prev)[wet | (h_prev > 10 * hm)]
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
    say("t %7.2f s (wall %6.1f s) vol %.5g m3  Q(x=1/4,1/2,3/4,out) %s / Q_in %.4g  inlet rate %.4g boundary rate %.4g imbalance %.3g m3  wet %.3f  %s" % (
        t, time.time() - t0, vol, " ".join("%.4g" % f for f in flows), Q, rin, rbd, vol - V0 - fsi - bfi, wet.mean(), dtxt))
    snaps.append((t, h.astype(np.float32), xm.astype(np.float32), ym.astype(np.float32), flows, vol))

np.savez_compressed(os.path.join("runs", a.tag + ".npz"),
                    x=cent[:, 0] + x0, y=cent[:, 1] + y0, z=el, n=n_man, Q=Q, D=D, ks=ks, hmin=hm, dx=a.dx * lam,
                    scale=lam, bed=a.bed, t=np.array([s[0] for s in snaps]),
                    h=np.array([s[1] for s in snaps[-4:]]), uh=np.array([s[2] for s in snaps[-4:]]),
                    vh=np.array([s[3] for s in snaps[-4:]]), flows=np.array([s[4] for s in snaps]),
                    vol=np.array([s[5] for s in snaps]), xs=np.array(xs_list) + x0, Lx=Lx, Ly=Ly, x0=x0, y0=y0)
say("saved runs/%s.npz; wall time %.1f s" % (a.tag, time.time() - t0))
