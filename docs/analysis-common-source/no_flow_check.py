"""
Sources with no discharge anywhere: what each surface of the evolving channel
does under each source field, over a time T, against the rate it is given.

Run from the worktree root:
    PYTHONPATH=src:tests python docs/analysis-common-source/no_flow_check.py
"""

import warnings

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net

U, T = 1e-3 / YR, 100 * YR                  # 1 mm/yr for 100 yr: 0.1 m


def dry(setter):
    net = _net()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST)
        net.set_segment_field(0, "Q", np.zeros(len(s.x[0])))
        net.set_Q_s_0(0.0)                  # a held supply would still enter
        setter(net)
        zt, zf, b = s.z_t.copy(), s.z_f.copy(), s.b.copy()
        s.evolve(1, T)
    return s, s.z_t - zt, s.z_f - zf, s.b - b, b


cases = {
    "source U": lambda net: net.set_source(U),
    "source U, channel_fraction 1": lambda net: net.set_source(U, channel_fraction=1.0),
    "source U, channel_fraction 0.3": lambda net: net.set_source(U, channel_fraction=0.3),
    "channel_source U": lambda net: net.set_channel_source(U),
    "floodplain_source U": lambda net: net.set_floodplain_source(U),
    "floodplain_source -U (sink)": lambda net: net.set_floodplain_source(-U),
}
for name, setter in cases.items():
    s, dzt, dzf, db, b = dry(setter)
    B = s._Bn
    print("%-32s thalweg rise / (U T): min %.17g max %.17g" % (name, dzt.min() / (U * T),
                                                                 dzt.max() / (U * T)))
    print("%-32s floodplain rise / (U T): min %.17g max %.17g" % ("", dzf.min() / (U * T),
                                                                    dzf.max() / (U * T)))
    print("%-32s width change max |db| %.3g m; substeps %d" % ("", np.abs(db).max(),
                                                              s.last_substeps))
    if "fraction 1" in name:
        print("%-32s thalweg / (U T B / b): max |ratio - 1| %.3g"
              % ("", np.abs(dzt / (U * T * B / b) - 1).max()))
    if "fraction 0.3" in name:
        print("%-32s thalweg / (U T 0.3 B / b) - 1: %.3g; floodplain / (U T 0.7 B / (B - b)) - 1: %.3g"
              % ("", np.abs(dzt / (U * T * 0.3 * B / b) - 1).max(),
                 np.abs(dzf / (U * T * 0.7 * B / (B - b)) - 1).max()))
