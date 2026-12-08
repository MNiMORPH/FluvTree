"""
Step 1: the two modes of the two-flow rows, linearized about uniform flow, and how each friction
weighting treats them over one cell.

CONTINUOUS. On a uniform bed, the code's rows d(z_t + l_p)/dx = -S_p (p = c, f), linearized about
uniform flow at depth h in the state y = (h, sigma): M y' = -N y, M = d(l_c, l_f)/d(h, sigma),
N = d(S_c, S_f)/d(h, sigma), from `_parts_two`'s exact derivatives. Eigenvalues mu of -M^-1 N:
  mu+ > 0, the DEPTH mode (backwater), decays upstream over lam_h = 1 / mu+;
  mu- < 0, the SPLIT mode, decays downstream over lam_s = -1 / mu-.
Compared with: lam_div = h / (kappa S), kappa = 10/3, h the channel depth, S the divided section's
friction slope (what the code's fitted weight uses now); lam_K = h_K / (kappa S), h_K = (5/3) K / K'
with K = K_c + K_f the divided conveyance (the depth at which a wide channel would have the same
relative growth of conveyance; h_K = h for a wide rectangular channel in bank); lam_F, the split's closed
form of the split-weight notes.
Slope-space directions: the depth mode's slopes N v+ normalized to a discharge-weighted mean of 1
(the S_bar decomposition takes it as (1, 1)), and w' (N v-), the S_bar of the split mode's slopes
(the decomposition takes it as 0), as a part of the mode's channel slope.

DISCRETE. One cell of length L, the standard step linearized (the weights' own derivatives drop
out at a uniform state): A y_j = B y_j+1 with
  A = M - L Psi_u N,  B = M + L Psi_d N,
Psi_u, Psi_d the 2x2 weights of the upper and lower node in slope space (Psi_u + Psi_d = I).
The amplification y_j+1 = R y_j: the depth mode's factor per cell UPSTREAM is 1 / rho_big, the
split's DOWNSTREAM rho_small; exact: exp(-L / lam_h) and exp(-L / lam_s).
Options:
  half       psi 1/2 on both rows (the build, friction_fit None)
  mirror     psi_h(lam_div) on the channel row, 1 - psi_h on the floodplain (the build, fit 10/3)
  split.5    S_bar decomposition, psi_h 1/2, psi_s(lam_F)   (split_weight "fitted", fit None)
  split.div  S_bar decomposition, psi_h(lam_div), psi_s(lam_F)   (fit 10/3: the flow solve now)
  split.K    S_bar decomposition, psi_h(lam_K), psi_s(lam_F)
  split.ex   S_bar decomposition, psi_h(lam_h), psi_s(lam_s)   (exact lengths)
  modal      Psi_u = (N V) diag(psi_h, 1 - psi_s) (N V)^-1, exact lengths (exact by construction)
Sections: the gravel section of tests/mixed_regime_cases.py (channel 100 m, banks 0.5 m, valley 300 m,
S of in-bank Froude 0.3) and Beaver Creek of docs/analysis-two-flow/beaver_y.py (sand; its channel width
and bank height at node 7 of the Y, valley 500 m, S 0.00238). Uniform flow at depth y over the banks.
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow python modes.py
"""
import sys, warnings
import numpy as np
import scipy.linalg
warnings.simplefilter("ignore")
import mixed_regime_cases as C
from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver, _fitted_psi

KAPPA = 10.0 / 3.0


def one(v):
    return np.array([float(v)])


def gravel(debord=False):
    S0 = C.slope_for_froude(0.3)
    x = np.arange(3) * 10.0
    zt = S0 * (30.0 - x)
    nw = build_network([[]], [[]], x=[x], z=[zt + 0.5], Q=[np.full(3, 100.0)], B=[np.full(3, C.VALLEY)],
                       x_bl=30.0, z_bl=0.5, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(3, C.B0))
    nw.set_segment_field(0, "thalweg", zt)
    s = EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", g=C.G,
                              floodplain_interaction="debord" if debord else None,
                              water_level="normal", flow_parts="two")
    return s, 0.5, C.B0, C.VALLEY, S0


def beaver():
    import beaver_y as BY
    net, s = BY.build("two")
    H = float((s.z_f - s.z_t)[7])
    return s, H, float(s.b[7]), BY.BV, BY.S2


def psi_of(r):
    return _fitted_psi(1.0 / r)[0]


def analyse(s, H, b, Bv, S0, y):
    h = H + y
    g = s._geometry_two(one(h), one(H), one(b), one(Bv))
    Kt = g["K_c"][0] + g["K_f"][0]
    Q = Kt * np.sqrt(S0)
    sig = np.sqrt(S0)
    p = s._parts_two(one(h), one(sig), one(H), one(b), one(Q), one(Bv))
    phi = p["Qf"][0] / Q
    M = np.array([[p["dlc_dh"][0], p["dlc_ds"][0]], [p["dlf_dh"][0], p["dlf_ds"][0]]])
    N = np.array([[p["dSc_dh"][0], p["dSc_ds"][0]], [0.0, p["dSf_ds"][0]]])
    mu, V = np.linalg.eig(-np.linalg.solve(M, N))
    mu, V = mu.real, V.real
    k = np.argsort(mu)                      # split (negative) first, depth second
    mu, V = mu[k], V[:, k]
    lam_h, lam_s = 1.0 / mu[1], -1.0 / mu[0]
    lam_div = h / (KAPPA * S0)
    hK = (5.0 / 3.0) * Kt / (g["dK_c"][0] + g["dK_f"][0])
    lam_K = hK / (KAPPA * S0)
    lam_F = float(s._split_length(one(h), one(H), one(b), one(Bv))[0][0])
    w = np.array([1.0 - phi, phi])          # discharge weights
    NV = N @ V
    dep = NV[:, 1] / (w @ NV[:, 1])         # depth mode's slopes, S_bar = 1
    spl = (w @ NV[:, 0]) / NV[0, 0]         # S_bar of the split mode's slopes / its channel slope
    return dict(h=h, Q=Q, phi=phi, M=M, N=N, NV=NV, w=w, lam_h=lam_h, lam_s=lam_s, lam_div=lam_div,
                lam_K=lam_K, hK=hK, lam_F=lam_F, dep=dep, spl=spl)


def factors(a, L, option):
    M, N, w = a["M"], a["N"], a["w"]
    I = np.eye(2)
    e = np.ones((2, 1))
    wt = w.reshape(1, 2)

    def sbar(psi_h, psi_s):
        return (1.0 - psi_s) * I + (psi_h + psi_s - 1.0) * (e @ wt)
    if option == "half":
        Pu = 0.5 * I
    elif option == "mirror":
        ph = psi_of(L / a["lam_div"])
        Pu = np.diag([ph, 1.0 - ph])
    elif option == "split.5":
        Pu = sbar(0.5, psi_of(L / a["lam_F"]))
    elif option == "split.div":
        Pu = sbar(psi_of(L / a["lam_div"]), psi_of(L / a["lam_F"]))
    elif option == "split.K":
        Pu = sbar(psi_of(L / a["lam_K"]), psi_of(L / a["lam_F"]))
    elif option == "split.ex":
        Pu = sbar(psi_of(L / a["lam_h"]), psi_of(L / a["lam_s"]))
    elif option == "modal":
        NV = a["NV"]
        Pu = NV @ np.diag([1.0 - psi_of(L / a["lam_s"]), psi_of(L / a["lam_h"])]) @ np.linalg.inv(NV)
    A = M - L * Pu @ N
    B = M + L * (I - Pu) @ N
    # the pencil A v = rho B v (generalized: B can be near singular where the depth mode's factor
    # downstream is huge), rho = alpha / beta
    ab = scipy.linalg.eigvals(A, B, homogeneous_eigvals=True)
    al, be = ab[0], ab[1]
    k = np.argsort(np.abs(al) / np.maximum(np.abs(be), 1e-300))
    if np.any(np.abs(al.imag) > 1e-12 * np.abs(al)) or np.any(np.abs(be.imag) > 1e-12 * np.abs(be)):
        return np.nan, np.nan
    al, be = al.real[k], be.real[k]
    return be[1] / al[1], al[0] / be[0]


OPTIONS = ("half", "mirror", "split.5", "split.div", "split.K", "split.ex", "modal")

if __name__ == "__main__":
    print(__doc__)
    for name, make in (("gravel, Debord off", lambda: gravel(False)), ("gravel, Debord on", lambda: gravel(True)),
                       ("Beaver Creek", beaver)):
        s, H, b, Bv, S0 = make()
        print("\n== %s: H %.4g m, b %.4g m, valley %.4g m, S %.6g" % (name, H, b, Bv, S0))
        print("%7s %8s %7s %9s %9s %9s %9s %9s %9s  %-16s %9s" % (
            "y [m]", "Q", "phi", "lam_h", "lam_div", "lam_K", "h_K/h", "lam_s", "lam_F",
            "depth slopes c,f", "Sbar(spl)"))
        rows = []
        for y in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
            a = analyse(s, H, b, Bv, S0, y)
            rows.append((y, a))
            print("%7.3f %8.2f %7.4f %9.4g %9.4g %9.4g %9.4f %9.4g %9.4g  %7.4f %7.4f %9.2e" % (
                y, a["Q"], a["phi"], a["lam_h"], a["lam_div"], a["lam_K"], a["hK"] / a["h"], a["lam_s"],
                a["lam_F"], a["dep"][0], a["dep"][1], a["spl"]))
        for L in (20.0, 100.0, 200.0, 1000.0):
            print("\n  cell L = %g m: depth mode, factor per cell upstream / exact; split mode, per cell"
                  " downstream / exact (exact: exp(-L/lam))" % L)
            print("  %7s %9s %9s | " % ("y [m]", "exact_h", "exact_s") + " | ".join("%-19s" % o for o in OPTIONS))
            for y, a in rows:
                eh, es = np.exp(-L / a["lam_h"]), np.exp(-L / a["lam_s"])
                cells = []
                for o in OPTIONS:
                    fh, fs = factors(a, L, o)
                    cells.append("%9.3g %9.3g" % (fh, fs))
                print("  %7.3f %9.3g %9.3g | " % (y, eh, es) + " | ".join(cells))
        sys.stdout.flush()
