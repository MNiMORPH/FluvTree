"""Field-scale bar field: the laboratory agent's bar_parts (docs/analysis-bar-field/bars.py, version of
2026-12-07 01:21:42, copied here unchanged as bars_lab_copy.py) with FIELD parameters, plus a run-out.

    field_params(m=2, L=400, H_over_ht=1.0, S_MARGIN=0.04) -> parameter dict
    field_bed(x, y, P) -> z, parts

The bar shapes, the staggered arrangement (rows y_j = j W / m, alternate rows offset by L / 2), the unit-bar
form (crowned top, gentle stoss, steeper lee, lobate front, tapered head), the confluence scours and the
construction classes are the laboratory agent's, so that the two scales use the same definitions.

FIELD PARAMETERS. Every length is set by keeping the laboratory agent's RATIOS (bars.LAB) to its row
spacing W / m (0.24 m) and wavelength L (1.0 m), with the field row spacing W_ROW and wavelength L below.
Each value is a PROPOSAL:
  W_ROW = 100 m        row spacing; belt width W = m W_ROW (threads keep their scale when the mode changes)
  L = 400 m            base wavelength (L / b_t = 7.1 with the threshold thread's b_t = 56.4 m; lab L / W_ROW = 4.17,
                       here 4.0)
  H = H_over_ht h_t    bar relief above the thalweg plane; h_t = 0.882 m (scale.out); base H / h_t = 1
  HS = 0.6 H           confluence scour (lab 3 / 5)
  b = b_frac W_ROW     bar half-width at the lee front; base b_frac = 0.708 (lab 0.17 / 0.24); taper 0.75 (lab)
  a_s = 0.30 L, a_l = 0.25 L, FRONT_RECESS = 0.12 L, sx_s = 0.10 L (lab, per L);  sy_s = 0.208 W_ROW (lab 0.05/0.24)
  crown 0.15 (lab)
  S_MARGIN = 0.04      greatest margin cross slope (lab 0.04)
  S_STOSS = 0.01       bar head slope relative to the valley plane (lab 0.02): the head rises at 0.005 against flow
  S_LEE = 0.10         lee face (lab 0.20). Field lee faces of gravel unit bars are often steeper (avalanche faces);
                       0.10 keeps the face (half-width H / (2 S_LEE) = 4.4 m) resolvable on a 2 to 4 m mesh.
  S_V = 0.005          valley slope (scale.py)
RUN-OUT (mine): downstream of x = nL L the bars and scours are faded out by T(x) = 0.5 (1 - tanh((x - nL L - 0.1 L)
  / (0.05 L))), and the bed is the plain valley plane beyond, so the outlet sits on a plane bed of known
  normal depth (the boundary condition of run_field.py).
"""
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bars_lab_copy as bl  # noqa: E402

H_T = 0.882   # threshold depth [m], scale.out
W_ROW = 100.0


def field_params(m=2, L=400.0, H_over_ht=1.0, S_MARGIN=0.04, S_LEE=0.10, S_STOSS=0.01, b_frac=0.708):
    H = H_over_ht * H_T
    return dict(W=m * W_ROW, m=m, L=L, H=H, HS=0.6 * H, b=b_frac * W_ROW, taper=0.75,
                a_s=0.30 * L, a_l=0.25 * L, S_MARGIN=S_MARGIN, S_STOSS=S_STOSS, S_LEE=S_LEE,
                FRONT_RECESS=0.12 * L, crown=0.15, sx_s=0.10 * L, sy_s=0.208 * W_ROW, S_V=0.005, z0=0.0)


def taper(x, P, nL):
    L = P["L"]
    return 0.5 * (1 - np.tanh((x - nL * L - 0.1 * L) / (0.05 * L)))


def thread_params(b=56.0, H_over_ht=1.5, S_MARGIN=0.04, L=400.0, A=30.0, W=200.0):
    """SINGLE SINUOUS THREAD cut into a flat bar-top surface (a second bed configuration, mine; PROPOSED):
    centerline y_c = W/2 + A T(x) sin(2 pi x / L); cross-section depth below the bar-top surface
    H 0.5 (1 - tanh((|n| - b/2) / delta)), delta = H / (2 S_MARGIN), n = (y - y_c) cos(centerline angle);
    b is the width at half depth. Bar-top surface = the valley plane. T(x) is the run-out fade, which here
    straightens the thread (A -> 0) so the outlet sits on a straight prismatic section."""
    return dict(kind="thread", b=b, H=H_over_ht * H_T, HS=0.0, S_MARGIN=S_MARGIN, L=L, A=A, W=W, m=1, S_V=0.005, z0=0.0)


def thread_parts(x, y, P, nL=3.0):
    T = taper(x, P, nL)
    k = 2 * np.pi / P["L"]
    yc = 0.5 * P["W"] + P["A"] * T * np.sin(k * x)
    slope = P["A"] * T * k * np.cos(k * x)
    n = (y - yc) * np.cos(np.arctan(slope))
    delta = P["H"] / (2 * P["S_MARGIN"])
    cut = P["H"] * 0.5 * (1 - np.tanh((np.abs(n) - 0.5 * P["b"]) / delta))
    return P["z0"] - P["S_V"] * x - cut, dict(cut=cut, n=n, T=T)


def field_bed(x, y, P, nL=3.0):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if P.get("kind") == "thread":
        return thread_parts(x, y, P, nL)
    _, parts = bl.bar_parts(x, y, P, x_first=-P["L"], x_last=(nL + 1) * P["L"])
    T = taper(x, P, nL)
    z = P["z0"] - P["S_V"] * x + T * (parts["bar"] - parts["scour"])
    parts["T"] = T
    return z, parts


def region_labels(x, y, P, nL=3.0):
    """The laboratory agent's construction classes (bars.region_labels), on the field bed.
    Thread bed: 2 'bar top' where the cut is < 0.1 H, 0 'thalweg' where > 0.9 H, 5 'margin' between."""
    z, Pt = field_bed(x, y, P, nL)
    if P.get("kind") == "thread":
        lab = np.full(z.shape, 5, int)
        lab[Pt["cut"] < 0.1 * P["H"]] = 2
        lab[Pt["cut"] > 0.9 * P["H"]] = 0
        return lab
    H, HS = P["H"], P["HS"]
    lab = np.full(z.shape, 5, int)
    lab[(Pt["fx"] > 0.8) & (Pt["fy"] > 0.8)] = 2
    mid = (Pt["fx"] >= 0.1) & (Pt["fx"] <= 0.8) & (Pt["fy"] > 0.5)
    lab[mid & (Pt["xi"] < 0)] = 3
    lab[mid & (Pt["xi"] >= 0)] = 4
    lab[(Pt["bar"] < 0.1 * H)] = 0
    lab[(Pt["scour"] >= 0.3 * HS) & (Pt["bar"] < 0.5 * H)] = 1
    return lab


if __name__ == "__main__":
    P = field_params()
    print(P)
    xx, yy = np.meshgrid(np.arange(0, 3.5 * P["L"], 2.0), np.arange(1.0, P["W"], 2.0))
    z, parts = field_bed(xx, yy, P)
    zr = z + P["S_V"] * xx
    w = xx < 3 * P["L"]
    print("detrended bed in the bar field: min %.2f max %.2f m; p5/50/95 %.2f %.2f %.2f" % (
        zr[w].min(), zr[w].max(), *np.percentile(zr[w], [5, 50, 95])))
    gy, gx = np.gradient(zr, 2.0)
    print("|dz/dy| p50/90/99 %.4f %.4f %.4f; detrended dz/dx p1/99 %.4f %.4f" % (
        *np.percentile(np.abs(gy[w]), [50, 90, 99]), *np.percentile(gx[w], [1, 99])))
    lab = region_labels(xx, yy, P)
    for k, v in bl.NAMES.items():
        print("  %-18s share %.3f" % (v, np.mean(lab[w] == k)))
