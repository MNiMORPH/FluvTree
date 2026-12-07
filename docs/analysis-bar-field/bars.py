"""Schematic field of braid bars on a sloping plane: Andy Wickert's staggered arrangement.

    bar_field(x, y, **params) -> z [m]       (x down-valley, y across, both [m])

ARRANGEMENT (AW, 2026-12-07): rows of bars across the belt, alternate rows offset by half a
wavelength: bars at positions 1, 3, 5 in one row and 2, 4 in the next. With m + 1 rows at
y_j = j W / m (j = 0..m), the two wall rows hold half bars (side bars) and the inner rows whole
(mid-channel) bars. This is the plan pattern of the double-Fourier free-bar form of linear bar
theory, eta = A cos(m pi y / W) cos(2 pi x / L): its crests lie at y = j W / m, alternating in x
by L / 2 from row to row. AW's three-row example (1,3,5 / 2,4 / 1,3,5) is mode m = 2.
Source of the Fourier form: the linear theory of free alternate and multiple bars (Colombini,
Seminara and Tubino 1987, JFM; Tubino, Repetto and Zolezzi 1999, J. Hydraul. Res.) -- FROM
MEMORY, not opened in this session.

SHAPE: the cosine form is a sinusoid with no flat tops, symmetric faces and no fronts. Each bar
here is instead a unit bar (Ashmore 1982; Smith 1974, as described in Bridge 2003, "Rivers and
Floodplains", ch. 5 -- FROM MEMORY, not opened in this session): a lobe with
  - a flat, gently crowned top (crown = extra height at the bar center, as a fraction of H);
  - a long, gently rising stoss side (bar head) of slope S_STOSS above the valley slope;
  - a short lee face of slope S_LEE at its downstream end, steeper than the stoss side;
  - a narrower head than front: the half-width grows from taper * b at the head to b at the front;
  - a lobate lee front, convex downstream, receding by FRONT_RECESS at the bar's edges, so the
    front is diagonal on each flank and on the half bars at the walls;
  - margins (flanks) of maximum cross slope S_MARGIN.
Each 1-D profile is a tanh step, 0.5 (1 - tanh(r / delta)), whose greatest slope is
H / (2 delta): delta = H / (2 S) for each face. Bars combine by their maximum (no stacking).
CONFLUENCE SCOURS: downstream of each bar's tail the two threads that pass it rejoin between the
bars of the neighboring rows, then split around the next bar of the same row (the confluence-bar
unit of braided rivers; Ashmore 1982, from memory). A Gaussian scour of depth HS sits there, at
(x_i + L/2, y_j). The thalwegs are the low ground that connects the scours diagonally, swinging
between bars.

The field is NOT a solution of any morphodynamic equation.
"""
import numpy as np

# Defaults: LABORATORY scale, chosen to compare with the scanned bed of the SAFL flume
# (docs/analysis-tofelde-2019/scan_geometry.out and scan_spectrum.out here). Each a PROPOSAL.
LAB = dict(
    W=0.48,            # belt (valley floor) width [m]: scan valley width median 47.7 cm
    m=2,               # mode: m + 1 rows (AW's 3-row example); scan has 0 to 3 threads, median 1
    L=1.0,             # bar wavelength [m]: autocorrelation of the scan's floor crosses zero at 0.28 m (L ~ 1.1 m)
    H=5.0e-3,          # bar relief above the thalweg [m]: scan main-thread relief median 4.4 mm, IQR 3.0 to 7.4
    HS=3.0e-3,         # extra depth of a confluence scour [m]: bar top to scour 8 mm; scan floor p90 - thalweg 10.5 mm
    b=0.17,            # half-width of a bar's top at its lee front [m] (half height); leaves V-shaped threads whose wetted width at 4 mm depth is about 18 cm (scan: W 13 to 16 cm at hmax 3.6 to 4 mm)
    taper=0.75,        # half-width at the bar head, as a fraction of b: the head is narrower than the lobe front
    a_s=0.30,          # stoss half-length: center to where the head is at half height [m]
    a_l=0.25,          # lee half-length: center to the lee front at half height, on the bar axis [m]
    S_MARGIN=0.04,     # greatest cross slope of the flanks: scan 0.03 to 0.045
    S_STOSS=0.02,      # greatest slope of the head, relative to the valley plane
    S_LEE=0.20,        # greatest slope of the lee face (11 degrees; below the angle of repose)
    FRONT_RECESS=0.12, # recession of the lee front at y = +-b from the axis [m]
    crown=0.15,        # crown at the bar center, fraction of H
    sx_s=0.10, sy_s=0.05,  # Gaussian half-widths of a scour, down and across [m]
    S_V=0.077,         # valley slope: scan valley-floor slope vs x 0.0772; along the thread 0.0704
    z0=0.0,            # bed elevation of the thalweg plane at x = 0 [m]
)


def scaled(lam, p=LAB):
    """Undistorted Froude scaling by lam: every length times lam, slopes unchanged."""
    q = dict(p)
    for k in ("W", "L", "H", "HS", "b", "a_s", "a_l", "FRONT_RECESS", "sx_s", "sy_s", "z0"):
        q[k] = p[k] * lam
    return q


def _step_down(r, delta):
    return 0.5 * (1.0 - np.tanh(r / delta))


def bar_parts(x, y, p=LAB, x_first=None, x_last=None):
    """Return (z, parts) where parts holds the bar elevation, scour depth, and helpers used to
    classify regions: Fx (head-to-lee profile 0..1), Fy (margin profile 0..1), the stoss/lee
    position s, and the nearest bar's local coordinates."""
    W, m, L, H = p["W"], p["m"], p["L"], p["H"]
    d_m = H / (2 * p["S_MARGIN"])
    d_s = H / (2 * p["S_STOSS"])
    d_l = H / (2 * p["S_LEE"])
    c = p["FRONT_RECESS"] / p["b"] ** 2
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    bar = np.zeros(np.broadcast(x, y).shape)
    scour = np.zeros_like(bar)
    region_fx = np.zeros_like(bar)
    region_fy = np.zeros_like(bar)
    xi_near = np.full_like(bar, np.inf)
    if x_first is None:
        x_first = np.min(x) - L
    if x_last is None:
        x_last = np.max(x) + L
    for j in range(m + 1):
        yj = j * W / m
        off = 0.5 * L * (j % 2)
        i0 = int(np.floor((x_first - off) / L)) - 1
        i1 = int(np.ceil((x_last - off) / L)) + 1
        for i in range(i0, i1 + 1):
            xc = off + i * L
            xi, eta = x - xc, y - yj
            bw = p["b"] * (p["taper"] + (1 - p["taper"]) * np.clip((xi + p["a_s"]) / (p["a_s"] + p["a_l"]), 0, 1))
            fy = _step_down(np.abs(eta) - bw, d_m)
            stoss = 1.0 - _step_down(xi + p["a_s"], d_s)
            lee = _step_down(xi + c * eta ** 2 - p["a_l"], d_l)
            fx = stoss * lee
            core = np.clip(1 - (eta / bw) ** 2, 0, None) * np.clip(
                1 - ((xi - 0.5 * (p["a_l"] - p["a_s"])) / (0.5 * (p["a_s"] + p["a_l"]))) ** 2, 0, None)
            bj = H * fx * fy * (1 + p["crown"] * core)
            upd = bj > bar
            bar = np.where(upd, bj, bar)
            region_fx = np.where(upd, fx, region_fx)
            region_fy = np.where(upd, fy, region_fy)
            xi_near = np.where(upd, xi, xi_near)
            # confluence scour downstream of this bar, between the neighboring rows' bars
            xs = xc + 0.5 * L
            scour += p["HS"] * np.exp(-0.5 * (((x - xs) / p["sx_s"]) ** 2 + ((y - yj) / p["sy_s"]) ** 2))
    z = p["z0"] - p["S_V"] * x + bar - scour
    return z, dict(bar=bar, scour=scour, fx=region_fx, fy=region_fy, xi=xi_near)


def bar_field(x, y, p=LAB):
    return bar_parts(x, y, p)[0]


def region_labels(x, y, p=LAB):
    """PROPOSED classes, from the construction (not from the flow):
    0 thalweg: bar < 0.1 H and scour < 0.3 HS;  1 confluence scour: scour >= 0.3 HS;
    2 bar top: fx > 0.8 and fy > 0.8;  3 bar head (stoss): 0.1 <= fx <= 0.8 upstream of the bar center, fy > 0.5;
    4 lee face: 0.1 <= fx <= 0.8 downstream of the center, fy > 0.5;  5 margin (flank): fy 0.1 to 0.8 and bar >= 0.1 H.
    """
    z, P = bar_parts(x, y, p)
    H, HS = p["H"], p["HS"]
    lab = np.full(z.shape, 5, int)
    lab[(P["fx"] > 0.8) & (P["fy"] > 0.8)] = 2
    mid = (P["fx"] >= 0.1) & (P["fx"] <= 0.8) & (P["fy"] > 0.5)
    lab[mid & (P["xi"] < 0)] = 3
    lab[mid & (P["xi"] >= 0)] = 4
    lab[(P["bar"] < 0.1 * H)] = 0
    lab[(P["scour"] >= 0.3 * HS) & (P["bar"] < 0.5 * H)] = 1
    return lab


NAMES = {0: "thalweg", 1: "confluence scour", 2: "bar top", 3: "bar head (stoss)", 4: "lee face", 5: "margin (flank)"}

if __name__ == "__main__":
    xx, yy = np.meshgrid(np.arange(0, 3.0, 0.002), np.arange(0, 0.48 + 1e-9, 0.002))
    z, P = bar_parts(xx, yy)
    zr = z + LAB["S_V"] * xx
    print("lab defaults:", LAB)
    print("detrended bed: min %.2f mm, max %.2f mm; 5/50/95 pct %.2f %.2f %.2f mm" % (
        zr.min() * 1e3, zr.max() * 1e3, *(np.percentile(zr, [5, 50, 95]) * 1e3)))
    gy = np.gradient(zr, 0.002, axis=0)
    gx = np.gradient(zr, 0.002, axis=1)
    print("|dz/dy| pct 50/90/99: %.4f %.4f %.4f; detrended dz/dx pct 1/99: %.4f %.4f" % (
        *np.percentile(np.abs(gy), [50, 90, 99]), *np.percentile(gx, [1, 99])))
    lab = region_labels(xx, yy)
    for k, v in NAMES.items():
        print("  %-18s share of bed %.3f" % (v, np.mean(lab == k)))
