"""
Width modes and the tapered bedrock floor on a network with a confluence (two heads -> one trunk).

What each test reads is what the confluence mechanism sets: the stored-sediment change over a step against the head
supplies and the outlet flux, with every node's storage computed from the grid (including GRLP's junction land areas);
and, at steady state, the face fluxes, which must be the head supply on each tributary and their sum on the trunk.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
QT, QM = 6000.0, 12000.0
BT, BM = 1500.0, 3000.0
S_EQ = 1.5e-4
QS_HEAD = C.sediment_discharge(QT, S_EQ)
XT = np.arange(0.0, 60e3 + 1.0, 2e3)              # tributaries: 31 nodes, last at 60 km
XM = np.arange(61e3, 200e3 + 1.0, 2e3)            # trunk from 61 km (1 km junction gap)
X_BL = XM[-1] + 2e3


def _network(floor_trunk=None, taper=None, z_scale=1.0):
    zm = S_EQ * (X_BL - XM) * z_scale
    zt = zm[0] + S_EQ * (XM[0] - XT) * z_scale
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                       z=[zt.copy(), zt.copy(), zm.copy()], Q=[np.full(XT.size, QT)] * 2 + [np.full(XM.size, QM)],
                       B=[np.full(XT.size, BT)] * 2 + [np.full(XM.size, BM)], S0=S_EQ, x_bl=X_BL, z_bl=0.0, Q_s_0=QS_HEAD)
    if floor_trunk is not None:
        rn.set_segment_field(0, "z_floor", zt - 1000.0)
        rn.set_segment_field(1, "z_floor", zt - 1000.0)
        rn.set_segment_field(2, "z_floor", floor_trunk(zm))
    return rn, DiffusionSolver(rn, C, width_mode="capped", floor_scale=taper)


def _storage_areas():
    """Storage area (width x length) per node in solver order (trib 0, trib 1, trunk), from the grid alone."""
    gap = XM[0] - XT[-1]
    at = np.empty(XT.size); at[1:-1] = BT * 0.5 * (XT[2:] - XT[:-2]); at[0] = BT * (XT[1] - XT[0])
    at[-1] = BT * 0.5 * ((XT[-1] - XT[-2]) + gap)
    am = np.empty(XM.size); am[1:-1] = BM * 0.5 * (XM[2:] - XM[:-2])
    am[0] = 2 * (0.5 * gap * BT) + 0.5 * (XM[1] - XM[0]) * BM        # GRLP junction land area
    am[-1] = BM * (0.5 * (XM[-1] - XM[-2]) + 0.5 * (X_BL - XM[-1]))
    return np.r_[at, at, am]


@pytest.mark.parametrize("taper", [None, 1.0])
def test_confluence_one_step_conserves_sediment(taper):
    floor = None if taper is None else (lambda zm: zm - 0.5)
    rn, sv = _network(floor_trunk=floor, taper=taper, z_scale=0.6)   # under-steep: aggradation and cover changes
    z0 = np.concatenate([rn.get_segment_field(s, "z").copy() for s in (0, 1, 2)])
    dt = 3e10
    sv.evolve(nt=1, dt=dt, tol=1e-10, max_iter=500)
    z1 = np.concatenate([rn.get_segment_field(s, "z") for s in (0, 1, 2)])
    Qs_out = sv.face_state()["Q_s"][-1]
    dV = np.sum((1.0 - C.lambda_p) * _storage_areas() * (z1 - z0))
    assert dV == pytest.approx(dt * (2 * QS_HEAD - Qs_out), rel=1e-8)
    assert dV != pytest.approx(0.0)


def test_confluence_steady_fluxes_sum_at_the_junction():
    rn, sv = _network(floor_trunk=lambda zm: zm - 0.3, taper=1.0, z_scale=0.8)
    for _ in range(40):
        sv.evolve(nt=10, dt=3e11, tol=1e-9, max_iter=300)
    st = sv.face_state()
    up = sv._fu[sv._fu >= 0]
    trib = up < 2 * XT.size
    assert np.allclose(st["Q_s"][trib], QS_HEAD, rtol=1e-6)
    assert np.allclose(st["Q_s"][~trib], 2 * QS_HEAD, rtol=1e-6)


def test_switched_off_tributary_carries_nothing_and_stays_put():
    # A spillway that is "off": Q = 0 on tributary 1 (and no supply at its head, through S0 = 0). The active branch
    # starts under-steep, so the step does real work (at steady state dV is rounding noise).
    # The off branch stands 10 m above the junction, so its junction face stays downhill even though the junction aggrades
    # ~5.7 m in the step: any water wrongly given to that face would move sediment and show.
    zm = 0.6 * S_EQ * (X_BL - XM)
    zt = zm[0] + 0.6 * S_EQ * (XM[0] - XT)
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                       z=[zt.copy(), zt + 10.0, zm.copy()], Q=[np.full(XT.size, QT), np.zeros(XT.size), np.full(XM.size, QT)],
                       B=[np.full(XT.size, BT)] * 2 + [np.full(XM.size, BM)], S0=[S_EQ, 0.0], x_bl=X_BL, z_bl=0.0)
    sv = DiffusionSolver(rn, C, width_mode="capped")
    z1_before = rn.get_segment_field(1, "z").copy()
    z0 = np.concatenate([rn.get_segment_field(s, "z").copy() for s in (0, 1, 2)])
    dt = 3e10
    sv.evolve(nt=1, dt=dt, tol=1e-10, max_iter=500)
    z1 = np.concatenate([rn.get_segment_field(s, "z") for s in (0, 1, 2)])
    # unchanged to rounding (the volume-first transform divides (1 - lambda) B z by (1 - lambda) B)
    assert np.allclose(rn.get_segment_field(1, "z"), z1_before, rtol=0, atol=1e-12)
    st = sv.face_state()
    up = sv._fu[sv._fu >= 0]
    off = (up >= XT.size) & (up < 2 * XT.size)
    assert np.all(st["Q_s"][off] == 0.0)
    dV = np.sum((1.0 - C.lambda_p) * _storage_areas() * (z1 - z0))
    assert dV == pytest.approx(dt * (QS_HEAD - st["Q_s"][-1]), rel=1e-8)
    assert abs(dV) > 1e3
