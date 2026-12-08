"""The candidate laws of laws.py side by side, computed (the agents' tables were
by hand). Columns: Shields stress over the threshold 0.0495; then for each law
q* and, in brackets, W* = q* / tau***1.5.
Also: the closed form of the gamma average against direct quadrature; the join of
each tail; the reference Shields stress of each law (where W* = 0.002); the
high-stress limit of the gamma average over Wong and Parker.
Run: python forms.py"""
import numpy as np
from scipy import integrate, optimize, stats
from scipy.special import gammaln
import laws
print(__doc__)
names = ["hard", "tail7.5", "tail14.2", "gamma7.49", "gamma3.69", "smooth0.1", "parker1990", "wilcock_crowe"]
print("%8s " % "tau*/c" + " ".join("%22s" % n for n in names))
for r in (0.3, 0.467, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 2.0, 4.0):
    t = r * laws.TAU_C
    print("%8.3f " % r + " ".join("%10.3e [%9.3e]" % (float(laws.by_name(n)(t)), float(laws.by_name(n)(t)) / t ** 1.5) for n in names))
print("\n0.467 is the sheet over the filled valley of the gravel test river; 1.2 is the self-formed channel.")
print("\nclosed form of the gamma average against quadrature (shape, tau*/c, closed, quadrature):")
for a in (3.69, 7.49):
    for r in (0.467, 1.0, 2.0):
        t = r * laws.TAU_C
        q = integrate.quad(lambda x: laws.hard(x) * stats.gamma.pdf(x, a, scale=t / a), laws.TAU_C, np.inf, epsabs=0, epsrel=1e-12)[0]
        print("  %5.2f %6.3f %.10e %.10e" % (a, r, float(laws.gamma(t, a)), q))
print("\njoin of each tail (exponent m on W*): tau*_j / tau*_c, q*_j, W*_j; value of the tail at the threshold as W*")
for m in (7.5, 14.2):
    tj = laws.TAU_C * (m + 1.5) / m; qj = float(laws.hard(tj))
    print("  m %5.1f: %.4f, %.4e, %.4f; %.4f" % (m, tj / laws.TAU_C, qj, qj / tj ** 1.5, float(laws.tail(laws.TAU_C, m)) / laws.TAU_C ** 1.5))
print("\nreference Shields stress (W* = 0.002) of each law, and over the threshold 0.0495:")
for n in names[1:]:
    f = laws.by_name(n)
    g = lambda t: float(f(t)) / t ** 1.5 - 0.002
    if g(1e-4) > 0:
        print("  %-10s W* stays above 0.002 down to tau* = 1e-4" % n); continue
    tr = optimize.brentq(g, 1e-4, 0.2)
    print("  %-10s %.4f  %.3f" % (n, tr, tr / laws.TAU_C))
print("\ngamma average over Wong and Parker at the same mean stress:")
for a in (3.69, 7.49):
    print("  shape %.2f: at 1.2 x threshold %.3f, at 2 x %.3f, at 4 x %.3f, at 20 x %.3f; limit Gamma(a + 1.5) / (Gamma(a) a**1.5) = %.4f" % (
        (a,) + tuple(float(laws.gamma(r * laws.TAU_C, a)) / float(laws.hard(r * laws.TAU_C)) for r in (1.2, 2, 4, 20))
        + (np.exp(gammaln(a + 1.5) - gammaln(a) - 1.5 * np.log(a)),)))
