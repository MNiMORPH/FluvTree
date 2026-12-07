"""Small synthetic hanging tributary junction (a few dozen nodes), the real case in miniature: a tributary carrying
20,000 m3/s onto an alluvial fill at S = 2e-4 that ends `drop` m above a trunk across a 0.7-km gap, with a bedrock
floor under the tributary that is `relief` m below its bed on average and varies node to node (seeded), and the
capped-width sand closure with the tapered floor (H = 1 m)."""
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)


def build(drop=40.0, relief=30.0, rough=15.0, nt=20, nm=15, QK=20000.0, QA=2000.0, B=1500.0, seed=1, taper=1.0):
    XK = np.arange(nt) * 1e3                     # tributary, 1-km nodes
    XM = XK[-1] + 700.0 + np.arange(nm) * 1e3     # trunk from 0.7 km past the tributary's last node
    X_BL = XM[-1] + 1e3
    zm = 2e-4 * (X_BL - XM)
    zk = zm[0] + drop + 2e-4 * (XK[-1] - XK)
    rng = np.random.default_rng(seed)
    fk = zk - relief + rough * rng.uniform(-1, 1, nt)
    fk = np.minimum(fk, zk)
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[XK.copy(), XK.copy(), XM.copy()],
                       z=[zk.copy(), zm[0] + 2e-4 * (XK[-1] + 700.0 - XK), zm.copy()],
                       Q=[np.full(nt, QK), np.full(nt, QA), np.full(nm, QK + QA)],
                       B=[np.full(nt, B)] * 2 + [np.full(nm, B)], S0=[2e-4, 2e-4], x_bl=X_BL, z_bl=0.0)
    rn.set_segment_field(0, "z_floor", fk)
    rn.set_segment_field(1, "z_floor", rn.get_segment_field(1, "z") - 1000.0)
    rn.set_segment_field(2, "z_floor", zm - 1000.0)
    return rn, DiffusionSolver(rn, C, width_mode="capped", floor_scale=taper)
