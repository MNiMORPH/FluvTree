"""
Non-erodible floor (segment field ``z_floor``) on the face-flux assembly.

What each test reads is what the floor mechanism sets:
- the bed elevation against the floor (never below it, and actually held on it);
- the stored-sediment change over a step against the fluxes through the head and the
  outlet, with storage computed from the grid (a node landing on the floor must pass on
  what it lost reaching it);
- the actual face flux through a bedrock reach, which must equal the supply (bypass),
  not the reach's transport capacity;
- release: a floored node whose supply exceeds its capacity aggrades off the floor.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
Q = 12000.0
X = np.arange(0.0, 200e3 + 1.0, 2e3)
X_BL = X[-1] + 2e3
S_EQ = 1.5e-4
QS_EQ = C.sediment_discharge(Q, S_EQ)
UP = X < 100e3


def _solver(z0, floor, Q_s_0):
    rn = build_network([[]], [[]], x=[X.copy()], z=[z0.copy()], Q=[np.full(X.size, Q)],
                       B=[np.full(X.size, 1.0e6)], S0=S_EQ, x_bl=X_BL, z_bl=0.0, Q_s_0=Q_s_0)
    rn.set_segment_field(0, "z_floor", floor.copy())
    return rn, DiffusionSolver(rn, C, width_mode="capped")


def _storage_length():
    L = np.empty(X.size)
    L[1:-1] = 0.5 * (X[2:] - X[:-2])
    L[0] = X[1] - X[0]
    L[-1] = 0.5 * (X[-1] - X[-2]) + 0.5 * (X_BL - X[-1])
    return L


def test_bed_never_cuts_below_the_floor_and_is_held_on_it():
    z0 = S_EQ * (X_BL - X)
    floor = np.where(UP, z0 - 3.0, z0 - 1000.0)
    rn, sv = _solver(z0, floor, 0.1 * QS_EQ)            # starved: incision
    for _ in range(20):
        sv.evolve(nt=1, dt=3e10, tol=1e-8, max_iter=300)
    z = rn.get_segment_field(0, "z")
    assert np.all(z >= floor - 1e-9)
    assert np.sum(np.abs(z - floor) < 1e-9) >= 5


def test_one_step_conserves_sediment_when_nodes_land_on_the_floor():
    z0 = S_EQ * (X_BL - X)
    floor = np.where(UP, z0 - 0.5, z0 - 1000.0)
    Qs0 = 0.1 * QS_EQ
    rn, sv = _solver(z0, floor, Qs0)
    dt = 3e10
    sv.evolve(nt=1, dt=dt, tol=1e-10, max_iter=500)       # first step: backward Euler
    z1 = rn.get_segment_field(0, "z")
    assert np.sum(np.abs(z1 - floor) < 1e-9) >= 3            # the floor was reached
    st = sv.face_state()
    Qs_out = st["Q_s_actual"][-1]
    dV = np.sum((1.0 - C.lambda_p) * 1.0e6 * _storage_length() * (z1 - z0))
    assert dV == pytest.approx(dt * (Qs0 - Qs_out), rel=1e-8)


def test_bedrock_reach_passes_the_supply_through_at_steady_state():
    # Upstream half: bare bedrock at three times the equilibrium slope. It cannot erode
    # and can carry more than it is given, so it must pass the supply on unchanged.
    z_low = S_EQ * (X_BL - X)
    z_mid = np.interp(100e3, X, z_low)
    floor = np.where(UP, z_mid + 3 * S_EQ * (100e3 - X), z_low - 1000.0)
    z0 = np.where(UP, floor, z_low)
    rn, sv = _solver(z0, floor, QS_EQ)
    for _ in range(40):
        sv.evolve(nt=10, dt=3e11, tol=1e-9, max_iter=300)
    st = sv.face_state()
    up_faces = st["on_floor"]
    assert up_faces.sum() >= UP.sum() - 1
    assert np.allclose(st["Q_s_actual"], QS_EQ, rtol=1e-6)
    assert np.all(st["Q_s"][up_faces] > 2 * QS_EQ)          # capacity exceeds the flux
    wide = ~up_faces
    assert np.allclose(st["S"][wide][1:], S_EQ, rtol=1e-4)


def test_floored_nodes_release_when_supply_exceeds_capacity():
    z0 = S_EQ * (X_BL - X)
    floor = np.where(UP, z0, z0 - 1000.0)                    # upstream starts on bedrock
    rn, sv = _solver(z0, floor, 3.0 * QS_EQ)                 # oversupplied: aggradation
    for _ in range(10):
        sv.evolve(nt=1, dt=3e10, tol=1e-8, max_iter=300)
    z = rn.get_segment_field(0, "z")
    assert not sv._active[UP].any()
    assert np.all(z[UP][:10] > floor[UP][:10] + 0.01)


def test_floor_needs_a_width_mode():
    z0 = S_EQ * (X_BL - X)
    rn = build_network([[]], [[]], x=[X.copy()], z=[z0.copy()], Q=[np.full(X.size, Q)],
                       B=[np.full(X.size, 1.0e6)], S0=S_EQ, x_bl=X_BL, z_bl=0.0)
    rn.set_segment_field(0, "z_floor", z0 - 1.0)
    sv = DiffusionSolver(rn, C)
    with pytest.raises(NotImplementedError):
        sv.evolve(nt=1, dt=1e9)


def test_no_sediment_moves_up_an_adverse_slope():
    # A pool behind a sill: the bed dips 2 m below its downstream neighbor at km 100.
    z0 = S_EQ * (X_BL - X)
    i = int(np.argmin(np.abs(X - 100e3)))
    z0[i] -= 2.0
    rn, sv = _solver(z0, z0 - 1000.0, QS_EQ)
    st = sv.face_state()
    adverse = st["S"] <= 0
    assert adverse.any()
    assert np.all(st["Q_s"][adverse] == 0.0)
    sv.evolve(nt=1, dt=3e9, tol=1e-10, max_iter=300)
    assert rn.get_segment_field(0, "z")[i] > z0[i]           # the pool fills


# --------------------------------------------------------------------------- #
# Tapered floor: cover factor g(h) = 1 - exp(-h / H) on each face's capacity
# --------------------------------------------------------------------------- #

H_COVER = 1.0


def _tapered(z0, floor, Q_s_0):
    rn = build_network([[]], [[]], x=[X.copy()], z=[z0.copy()], Q=[np.full(X.size, Q)],
                       B=[np.full(X.size, 1.0e6)], S0=S_EQ, x_bl=X_BL, z_bl=0.0, Q_s_0=Q_s_0)
    rn.set_segment_field(0, "z_floor", floor.copy())
    return rn, DiffusionSolver(rn, C, width_mode="capped", floor_scale=H_COVER)


def test_tapered_floor_holds_the_bed_on_a_thin_cover():
    z0 = S_EQ * (X_BL - X)
    floor = np.where(UP, z0 - 3.0, z0 - 1000.0)
    rn, sv = _tapered(z0, floor, 0.1 * QS_EQ)              # starved: incision
    for _ in range(20):
        sv.evolve(nt=1, dt=3e10, tol=1e-8, max_iter=300)
    h = rn.get_segment_field(0, "z") - floor
    assert np.all(h >= -1e-6)
    assert np.min(h[UP]) < 0.5 * H_COVER                     # it reached the bedrock


def test_tapered_floor_one_step_conserves_sediment():
    z0 = S_EQ * (X_BL - X)
    floor = np.where(UP, z0 - 0.5, z0 - 1000.0)
    Qs0 = 0.1 * QS_EQ
    rn, sv = _tapered(z0, floor, Qs0)
    dt = 3e10
    sv.evolve(nt=1, dt=dt, tol=1e-10, max_iter=500)
    z1 = rn.get_segment_field(0, "z")
    Qs_out = sv.face_state()["Q_s"][-1]
    dV = np.sum((1.0 - C.lambda_p) * 1.0e6 * _storage_length() * (z1 - z0))
    assert dV == pytest.approx(dt * (Qs0 - Qs_out), rel=1e-8)


def test_tapered_bedrock_reach_carries_its_supply_on_a_thin_cover():
    z_low = S_EQ * (X_BL - X)
    z_mid = np.interp(100e3, X, z_low)
    floor = np.where(UP, z_mid + 3 * S_EQ * (100e3 - X), z_low - 1000.0)
    z0 = np.where(UP, floor + 2.0, z_low)
    rn, sv = _tapered(z0, floor, QS_EQ)
    for _ in range(40):
        sv.evolve(nt=10, dt=3e11, tol=1e-9, max_iter=300)
    st = sv.face_state()
    assert np.allclose(st["Q_s"], QS_EQ, rtol=1e-6)            # supply passes through
    bed = st["cover"] < 3 * H_COVER
    assert bed.sum() >= UP.sum() - 2                           # the bedrock reach
    # on it, the cover is the thickness at which the cover factor passes the supply
    cap = C.sediment_discharge(Q, st["S"][bed])
    assert np.allclose(st["cover"][bed], -H_COVER * np.log(1 - QS_EQ / cap), rtol=1e-3)
