"""Candidate gravel transport laws that are continuous through the threshold of
motion, as functions of the Shields stress: q*(tau*). All keep Wong and Parker
(2006), q* = 3.97 (tau* - 0.0495)**1.5, as the law they are built on.

hard        Wong and Parker (2006), zero below the threshold (the library's law).
tail(m)     A power-law tail W* = q* / tau***1.5 proportional to tau***m below a
            join, Wong and Parker above it; the join is where the two have the same
            value and slope, tau*_j = tau*_c (m + 1.5) / m. m = 7.5 is the exponent
            of Wilcock and Crowe (2003) below their reference stress, m = 14.2 that
            of Parker (1990). For m = 7.5 the join is at 1.2 tau*_c.
gamma(a)    Wong and Parker applied locally and averaged over a gamma distribution
            of local stress about the section's mean, shape a (Monsalve et al.,
            2020: 7.49 at low flow to 3.69 at bankfull, Oak Creek). Closed form
            with Tricomi's function U.
parker1990  Parker (1990, J. Hydraul. Res. 28, eq. 5, 9, 19; read in the paper):
            W* = 0.00218 G(phi), phi = tau* / 0.0386, for one grain size (his
            straining function omega = 1). Not built on Wong and Parker.
wilcock_crowe  Wilcock and Crowe (2003, J. Hydraul. Eng. 129, eq. 6, 7; read in the
            paper): W* = 0.002 phi**7.5 below phi = 1.35 and
            14 (1 - 0.894 / phi**0.5)**4.5 above, phi = tau* / 0.036 (their
            reference stress for a bed with no sand), for one grain size. Not built
            on Wong and Parker.
smooth(d)   The trial of analysis-gravel-threshold: the excess stress x replaced by
            (x + sqrt(x**2 + (d tau*_c)**2)) / 2. No basis in data.
"""
import numpy as np
from scipy.special import hyperu, gammaln

PHI, TAU_C = 3.97, 0.0495


def hard(t, phi=PHI, tc=TAU_C):
    return phi * np.maximum(t - tc, 0.0) ** 1.5


def tail(t, m, phi=PHI, tc=TAU_C):
    t = np.asarray(t, float)
    tj = tc * (m + 1.5) / m
    qj = phi * (tj - tc) ** 1.5
    return np.where(t >= tj, phi * np.maximum(t - tc, 0.0) ** 1.5,
                    qj * (np.maximum(t, 0.0) / tj) ** (m + 1.5))


def gamma(t, a, phi=PHI, tc=TAU_C):
    t = np.maximum(np.asarray(t, float), 1e-300)
    x = a * tc / t                                   # threshold over the scale
    with np.errstate(under="ignore", over="ignore", invalid="ignore"):
        ln = (gammaln(2.5) - gammaln(a) + (a + 1.5) * np.log(tc) - a * np.log(t / a)
              - x + np.log(hyperu(2.5, a + 2.5, x)))
        return np.where(x < 700.0, phi * np.exp(ln), 0.0)


def smooth(t, d=0.1, phi=PHI, tc=TAU_C):
    x = np.asarray(t, float) - tc
    return phi * (0.5 * (x + np.sqrt(x * x + (d * tc) ** 2))) ** 1.5


def parker1990(t, **kw):
    t = np.maximum(np.asarray(t, float), 1e-300)
    p = t / 0.0386
    with np.errstate(invalid="ignore", over="ignore"):
        G = np.where(p > 1.59, 5474.0 * np.maximum(1.0 - 0.853 / p, 0.0) ** 4.5,
                     np.where(p >= 1.0, np.exp(14.2 * (p - 1.0) - 9.28 * (p - 1.0) ** 2),
                              p ** 14.2))
    return 0.00218 * G * t ** 1.5


def wilcock_crowe(t, **kw):
    t = np.maximum(np.asarray(t, float), 1e-300)
    p = t / 0.036
    with np.errstate(invalid="ignore"):
        W = np.where(p < 1.35, 0.002 * p ** 7.5,
                     14.0 * np.maximum(1.0 - 0.894 / np.sqrt(p), 0.0) ** 4.5)
    return W * t ** 1.5


def by_name(name):
    """'hard', 'tail7.5', 'gamma3.69', 'smooth0.1' -> a function of tau* (and of
    phi and tau*_c by keyword)."""
    for key, f in (("tail", tail), ("gamma", gamma), ("smooth", smooth)):
        if name.startswith(key):
            p = float(name[len(key):])
            return lambda t, phi=PHI, tc=TAU_C: f(t, p, phi=phi, tc=tc)
    if name in ("hard", "parker1990", "wilcock_crowe"):
        return globals()[name]
    raise ValueError(name)
