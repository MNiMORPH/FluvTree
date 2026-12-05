"""
The Jacobian of the evolving channel's system with sources, against central
differences of its residuals (the pattern of _jacobian_miss in
tests/test_base_level_fields.py), with the default share by width and with a
share given for the channel.

The whole Jacobian's miss is set by terms that have nothing to do with the
sources (1.1e-7 of its largest entry here, with or without them), so the
check is made on what the sources add: the Jacobian with sources less that
without, against central differences of the residuals with sources less
those without. That is the identity the source terms must satisfy, and it
reads them alone.

Run from the worktree root:
    PYTHONPATH=src:tests python docs/analysis-common-source/jacobian_check.py
"""

import warnings

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net

U = 1e-2 / YR                                # large, so that its partials show


def solver():
    net = _net(2.0, x=np.linspace(0.0, 100e3, 21))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST)
        s.evolve(1, 20 * YR)                  # a width that moves
    return s


def source_jacobian_miss(s, sources):
    """Largest miss of what the sources add to the Jacobian, against central
    differences of what they add to the residuals, relative to the largest
    entry of what they add."""
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR
    none = s._read_sources()
    for key in none:
        none[key] = np.zeros(n)

    def system(x, q, jacobian):
        s._sources = q
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, jacobian)

    x = np.concatenate([zt, zf, h])
    J_on = system(x, sources, True)[2].toarray()
    dJ = J_on - system(x, none, True)[2].toarray()
    miss = 0.0
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        dR = ((system(xp, sources, False)[0] - system(xp, none, False)[0])
              - (system(xm, sources, False)[0] - system(xm, none, False)[0])) / (2.0 * dx)
        miss = max(miss, np.abs(dR - dJ[:, k]).max())
    return miss / np.abs(dJ).max(), np.abs(dJ).max()


cases = {
    "source_rate 0.5 U alone": lambda net: None,
    "source U, by width": lambda net: net.set_source(U),
    "source U, channel_fraction 0.8": lambda net: net.set_source(U, channel_fraction=0.8),
    "channel_source U, floodplain_source -0.5 U": lambda net: (
        net.set_channel_source(U), net.set_floodplain_source(-0.5 * U)),
    "all four": lambda net: (net.set_source(U, channel_fraction=0.8),
                             net.set_channel_source(-U), net.set_floodplain_source(2 * U)),
}
for name, setter in cases.items():
    s = solver()
    setter(s.network)
    q = s._read_sources(source_rate=0.5 * U)
    miss, size = source_jacobian_miss(s, q)
    print("%-45s miss %.3g of the largest entry the sources add (%.3g)" % (name, miss, size))
