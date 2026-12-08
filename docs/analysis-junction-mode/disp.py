"""Dispersion from the saved Jacobians: for each eigenpair of A = (D - I)/dt with Re > 0,
the wavelength of its width part (median phase turn per node over nodes with |b| > 0.3 max),
in nodes and in km.   python disp.py NAME DX_KM ..."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
args = sys.argv[1:]
for name, dx in zip(args[::2], args[1::2]):
    dx = float(dx)
    Z = np.load(os.path.join(HERE, "out", "jm_%s.npz" % name))
    D = Z["D"]; m = D.shape[0]; n = m // 3
    lam, V = np.linalg.eig((D - np.eye(m)) / 1e-3)
    j = np.argsort(-lam.real)
    rows = []
    for i in j:
        if lam[i].real <= 0 or lam[i].imag < 0:
            continue
        vb = V[2 * n:, i]
        big = np.abs(vb) > 0.3 * np.abs(vb).max()
        r = vb[1:] / np.where(vb[:-1] == 0, 1, vb[:-1])
        ok = big[1:] & big[:-1]
        ph = np.median(np.angle(r[ok])) if ok.any() else np.nan
        zt = np.linalg.norm(V[:n, i]) / np.linalg.norm(vb)
        rows.append((lam[i].real, lam[i].imag, ph, 2 * np.pi / abs(ph) if ph else np.inf, zt))
    print("%s (dx %g km): %d growing pairs" % (name, dx, len(rows)))
    for r in rows[:6] + rows[-3:]:
        print("   Re %.3f Im %.3f /yr  phase/node %+.3f rad  wavelength %.2f nodes = %.1f km  |z_t|/|b| %.4f"
              % (r[0], r[1], r[2], r[3], r[3] * dx, r[4]))
