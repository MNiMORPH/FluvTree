"""The exponential shape's moments against a direct mean over 400,000 bands (ground heights at the
exponential's quantiles), and _bands' derivatives against central differences. Run from this folder:
PYTHONPATH=../../src:../../tests python check_bands.py"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as M
s, x = M.solver(M.CASES["F_backwater"], 200.0, "plain")
s._floodplain_relief = 0.2
for shape in ("even", "exponential"):
    s._floodplain_shape = shape
    X = np.array([-0.199, -0.19, -0.15, -0.05, 0.0, 0.1, 0.5, 2.0])
    y, dy, m, dm, d, dd = s._bands(X)[:6]
    N = 400000
    q = (np.arange(N) + 0.5) / N
    e = -0.2 * np.log1p(-q) - 0.2 if shape == "exponential" else 0.2 * (2 * q - 1)  # ground over bank top
    worst = 0.0
    for k, xk in enumerate(X):
        dep = np.maximum(xk - e, 0.0)
        yd, md, Fd = dep.mean(), (dep ** (5 / 3)).mean(), (dep > 0).mean()
        dd_ = yd / Fd if Fd > 0 else 0.0
        worst = max(worst, abs(y[k] / yd - 1), abs(m[k] / md - 1), abs(dy[k] / Fd - 1), abs(d[k] / dd_ - 1))
    print("%-11s direct mean over bands: largest relative difference in y, m, F, d: %.2e" % (shape, worst))
    eps = 1e-6
    p_, m_ = s._bands(X + eps), s._bands(X - eps)
    dF = s._bands(X)[6]
    for name, val, k in (("dy", dy, 0), ("dm", dm, 2), ("dd", dd, 4), ("dF", dF, 1)):
        cd = (p_[k] - m_[k]) / (2 * eps)
        print("   %s against central differences: largest abs %.2e (largest value %.3e)"
              % (name, np.max(np.abs(cd - val)), np.max(np.abs(val))))
