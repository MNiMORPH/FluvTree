"""
A hanging tributary junction: a large flow switched onto a tributary whose last node stands 40 m above the trunk across a
0.7-km gap, over a rough bedrock floor (the Moose Lake-Kettle case of the valley-network handoff, in miniature).

Picard, which lags the face conductance, diverges here: the conductance switches off on an adverse face and on a node
cut to the floor, so each linear solve sees the junction face either shut or wide open. The step is retaken by Newton.

What each test reads is what the step must satisfy: the residual of the discrete equations at the returned bed, from the
solver's own face assembly (A(z) z - b(z), in meters), the bed against the floor (a backward-Euler step cannot cross it:
outflow vanishes on the floor and inflow is not negative), and the stored-sediment change against the head supplies and
the outlet flux.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
YR = 3.15576e7
NT, NM = 20, 15
XK = np.arange(NT) * 1e3                       # tributary, 1-km nodes
XM = XK[-1] + 700.0 + np.arange(NM) * 1e3      # trunk, from 0.7 km past the tributary's last node
X_BL = XM[-1] + 1e3
QK, QA, B = 20000.0, 2000.0, 1500.0


def _network(drop=40.0, relief=30.0, rough=15.0):
    zm = 2e-4 * (X_BL - XM)
    zk = zm[0] + drop + 2e-4 * (XK[-1] - XK)
    fk = np.minimum(zk - relief + rough * np.random.default_rng(1).uniform(-1, 1, NT), zk)
    za = zm[0] + 2e-4 * (XK[-1] + 700.0 - XK)
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[XK.copy(), XK.copy(), XM.copy()],
                       z=[zk, za, zm], Q=[np.full(NT, QK), np.full(NT, QA), np.full(NM, QK + QA)],
                       B=[np.full(NT, B)] * 2 + [np.full(NM, B)], S0=[2e-4, 2e-4], x_bl=X_BL, z_bl=0.0)
    rn.set_segment_field(0, "z_floor", fk)
    rn.set_segment_field(1, "z_floor", za - 1000.0)
    rn.set_segment_field(2, "z_floor", zm - 1000.0)
    return rn, DiffusionSolver(rn, C, width_mode="capped", floor_scale=1.0)


def _flat(rn):
    return np.concatenate([rn.get_segment_field(s, "z").copy() for s in (0, 1, 2)])


def _split(sv, z):
    return [z[a:a + n].copy() for a, n in zip(sv._starts, sv._lengths)]


def _residual(sv, z0, z1, dt):
    """Residual of the backward-Euler step z0 -> z1 (meters): the face assembly at z1 applied to z1."""
    A, b = sv._assemble_faces(_split(sv, z1), dt, _split(sv, z0), 1.0, z0, sv.geometry.storage_volume(z0),
                              sv._read_floor(), None)
    return (A @ z1 - b) / sv.geometry.storage_jacobian(z1)


@pytest.mark.parametrize("dt_yr", [1.0, 10.0])
def test_hanging_junction_step_solves_its_equations(dt_yr):
    rn, sv = _network()
    z0 = _flat(rn); dt = dt_yr * YR
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)          # no step accepted unconverged
        sv.evolve(nt=1, dt=dt, tol=1e-6, max_iter=100)
    z1 = _flat(rn)
    assert np.max(np.abs(_residual(sv, z0, z1, dt))) < 1e-5
    assert np.all(z1 >= sv._read_floor() - 1e-9)
    assert np.max(np.abs(z1 - z0)) > 10.0                     # the knickpoint did real work


def test_hanging_junction_step_conserves_sediment():
    rn, sv = _network()
    z0 = _flat(rn); dt = 10.0 * YR
    sv.evolve(nt=1, dt=dt, tol=1e-6, max_iter=100)
    z1 = _flat(rn)
    st = sv.face_state()
    head = np.nonzero(sv._fu < 0)[0]
    supply = sum(C.sediment_discharge_capped(sv._fQ[f], 2e-4, B) for f in head)
    dV = np.sum((1.0 - C.lambda_p) * sv._node_area * (z1 - z0))
    assert dV == pytest.approx(dt * (supply - st["Q_s"][-1]), rel=1e-6)


def test_picard_alone_still_reports_non_convergence():
    rn, sv = _network()
    with pytest.warns(RuntimeWarning, match="did not converge"):
        sv.evolve(nt=1, dt=YR, tol=1e-6, max_iter=100, iteration="picard")


def test_newton_and_picard_reach_the_same_bed_where_picard_converges():
    # no hanging drop and no reachable floor: Picard converges, so the two iterations solve the same equations twice
    runs = []
    for it in ("picard", "newton"):
        rn, sv = _network(drop=0.0, relief=1000.0, rough=0.0)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            for _ in range(3):
                sv.evolve(nt=1, dt=YR, tol=1e-9, max_iter=200, iteration=it)
        runs.append(_flat(rn))
    assert np.max(np.abs(runs[1] - runs[0])) < 1e-6
    assert np.max(np.abs(runs[0] - _flat(_network(drop=0.0, relief=1000.0, rough=0.0)[0]))) > 0.1


def test_newton_bdf2_steps_keep_the_bed_on_the_floor_and_conserve():
    # BDF2 is not bound-preserving: a node whose outflow has shut off (cover 0) still moves by the extrapolated
    # history. Picard steps such nodes as backward Euler; Newton must too (here, without it, step 2 ends 10.8 m
    # below the floor). The budget closes with the step's own per-node weights: sum A (a z1 - b z0 + c zm) = dt F.
    rn, sv = _network()
    fl = sv._read_floor(); dt = YR
    head = np.nonzero(sv._fu < 0)[0]
    supply = sum(C.sediment_discharge_capped(sv._fQ[f], 2e-4, B) for f in head)
    zm, z0 = None, _flat(rn)
    for step in range(4):
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            sv.evolve(nt=1, dt=dt, tol=1e-6, max_iter=100, iteration="newton")
        z1 = _flat(rn)
        assert np.min(z1 - fl) > -1e-6, (step, np.min(z1 - fl))
        if zm is not None:
            wt = sv._step_weights
            dV = np.sum((1.0 - C.lambda_p) * sv._node_area * (wt["a"] * z1 - wt["b"] * z0 + wt["c"] * zm))
            assert dV == pytest.approx(dt * (supply - sv.face_state()["Q_s"][-1]), rel=1e-6)
        zm, z0 = z0, z1
