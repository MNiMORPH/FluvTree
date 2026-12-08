"""
The evolving channel takes Newton's iteration in the scaled depth
eta = h / h_ref, h_ref the normal depth at the discharge, the width and the
floodplain's slope at the start of the solve, rounded to a power of two
(``_depth_scale``): the depth columns of the matrix it factors are those of
the Jacobian times h_ref, the update of the depth is h_ref times the step in
eta, and the condition number of that matrix no longer grows as the
discharge falls. Results are those of the iteration in h, to the bit.

Network: gravel (D = 0.03 m, k_w = 4.880e-4, Xi = 0.1), two tributaries of
20 km (20 nodes) joining a trunk of 20 km (20 nodes), slope 0.005, valley
500 m, steps of 20 yr (docs/analysis-scaled-depth/).
"""

import warnings

import numpy as np
import pytest

import fluvtree.solvers.evolving_channel as ec
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
GRAVEL = GravelClosure(D=0.03)
XT = np.linspace(0.0, 19e3, 20)
XM = np.linspace(20e3, 39e3, 20)


def _network(q0, q1):
    S = 0.005
    zm = S * (40e3 - XM)
    zt = zm[0] + S * (XM[0] - XT)
    Q = [np.full(20, q0), np.full(20, q1), np.full(20, q0 + q1)]
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()], Q=Q, B=[np.full(20, 500.0)] * 3,
                         S0=S, x_bl=40e3, z_bl=0.0, water_surface_bl="normal")


def _solver(q0=100.0, q1=100.0, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(_network(q0, q1), GRAVEL, Xi=0.1, k_w=4.880e-4, **kw)


@pytest.fixture
def factored(monkeypatch):
    """Every matrix the solver factors, with its right-hand side and solution."""
    seen = []
    inner = ec.spsolve

    def spsolve(A, rhs):
        x = inner(A, rhs)
        seen.append((A.toarray(), np.array(rhs), np.array(x)))
        return x
    monkeypatch.setattr(ec, "spsolve", spsolve)
    return seen


def test_h_ref_is_the_normal_depth_at_the_start_rounded_to_a_power_of_two():
    """h_ref = (Q / (K b S^(1/2)))^(3/5), S the floodplain surface's slope over
    the reach below, to the nearest power of two; 1 where there is no
    discharge; and eta = h / h_ref within a factor of two of 1 in the initial
    channel, which is in normal flow."""
    s = _solver(100.0, 25.0)
    h, h_ref = s.h.copy(), s._depth_scale()
    s.network.set_segment_field(1, "Q", np.zeros(20))
    s.network.set_segment_field(2, "Q", np.full(20, 100.0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s._take_state()
    r = s._depth_scale()
    Q, zf = s._Qn, s.z_f
    z_d = np.where(s._down < 0, 0.0, zf[np.maximum(s._down, 0)])
    S = (zf - z_d) / s._Ldown
    wet = Q > 0
    h_n = (Q[wet] / (GRAVEL._resistance_coefficient() * s.b[wet] * np.sqrt(S[wet]))) ** 0.6
    assert np.all(np.log2(r) == np.round(np.log2(r)))              # powers of two
    assert np.all(np.abs(np.log2(r[wet] / h_n)) <= 0.5)             # the nearest one
    assert np.all(r[~wet] == 1.0)                                   # no discharge
    assert np.all((h / h_ref > 0.5) & (h / h_ref < 2.0))


def test_flow_alone_factors_the_depth_columns_times_h_ref_and_steps_h_by_h_ref_eta(factored):
    s = _solver(100.0, 25.0)
    h0 = s.h * 1.05                                     # off the solution
    s.h = h0
    h_ref = s._depth_scale()
    assert np.any(h_ref != 1.0)
    h1, _ = s._flow_only(tol=0.0, max_iter=1)
    A, rhs, x = factored[0]
    J = s._energy_rows(s.z_t, s.z_f, h0, s.b, True)[1].toarray()
    assert np.array_equal(A, J * h_ref)                 # columns times h_ref, exactly
    assert np.array_equal(h1, h_ref * (h0 / h_ref + x)) # h = h_ref eta at the end
    assert np.allclose(h1, h0 + h_ref * x, rtol=1e-15, atol=0.0)


def test_coupled_solve_factors_the_depth_columns_times_h_ref(factored):
    s = _solver(100.0, 25.0)
    n = s._n
    s._take_state()
    s._closed_fixed = (s.z_f - s.z_t) <= 0.0
    zt, zf, h, b = s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy()
    out = s._newton(20 * YR, 0.0, 1)
    A, rhs, x = factored[0]
    J = s._reduced(zt, zf, h, b, (zt, zf, b), 20 * YR, True)[2].toarray()
    cols = np.concatenate([np.ones(2 * n), s._depth_scale()])
    assert np.array_equal(A, J * cols)
    # the first trial (no damping) is taken: h = h_ref eta at the end
    h_ref = s._depth_scale()
    assert np.array_equal(out[2], h_ref * (h / h_ref + x[2 * n:]))


@pytest.mark.parametrize("solve", ["flow", "coupled"])
def test_the_condition_of_the_matrix_solved_does_not_grow_as_the_discharge_falls(factored, solve):
    """At the converged flow over one state, tributary 1 at f of its discharge:
    the condition number of the matrix factored by one more iteration. In h it
    grows as h^-1, f^(-3/5) (about 60 from f = 1e-3 to 1e-6); in eta the
    discharge cancels. (At f = 1e-9 the flow alone does not converge from this
    state, with the iteration in h or in eta: docs/analysis-scaled-depth/NOTES.md.)"""
    conds = []
    for f in (1e-3, 1e-6):
        s = _solver()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.evolve(2, 20 * YR)
        s.network.set_segment_field(1, "Q", np.full(20, f * 100.0))
        s.network.set_segment_field(2, "Q", np.full(20, (1.0 + f) * 100.0))
        s._take_state()
        h, ok = s._flow_only(tol=1e-12, max_iter=100)
        assert ok
        s.h = h
        del factored[:]
        if solve == "flow":
            s._flow_only(tol=0.0, max_iter=1)
        else:
            s._closed_fixed = s._closed.copy()
            s._newton(1.0, 0.0, 1)
        sv = np.linalg.svd(factored[0][0], compute_uv=False)
        conds.append(sv[0] / sv[-1])
    assert conds[1] < 4.0 * conds[0], conds


def test_results_at_ordinary_discharge_are_those_of_the_iteration_in_h():
    """Three steps of 20 yr, tributaries of 100 and 30 m3/s: thalweg,
    floodplain, width and depth at the ends of the three segments equal, to the
    bit, those of the solver before the scaled depth (2726f1f), as regenerated
    after the one valley-wall cap (the head supply of a self-formed head by the
    power law, which moved them by rounding: z_t up to 2.6e-13 m)."""
    s = _solver(100.0, 30.0, floodplain_relief=0.0)     # the solver before, on its flat floodplain
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(3, 20 * YR)
    ref = {
        "z_t": ['0x1.8e703ffdc0377p+7', '0x1.a1a498d04d603p+6', '0x1.8ea0f300019d4p+7',
                '0x1.a1a4acc59a311p+6', '0x1.8da4a66c20780p+6', '0x1.1a4b6874355f2p+2'],
        "z_f": ['0x1.8fa1a1b2d2723p+7', '0x1.a3ffe502ae632p+6', '0x1.8fd1c10b558e7p+7',
                '0x1.a3fff4ef9c2a1p+6', '0x1.8ffff0d93f32bp+6', '0x1.3fffffee33047p+2'],
        "b": ['0x1.988f945ad0e32p+6', '0x1.9d7752940bdc0p+6', '0x1.eaebdffa84917p+4',
              '0x1.f02c60c17e83cp+4', '0x1.0cc18a09641a6p+7', '0x1.0cc1e1aea0edcp+7'],
        "h": ['0x1.30c07671b8ab8p-1', '0x1.2da5d05374f2cp-1', '0x1.3068114ab94fdp-1',
              '0x1.2da3f0e9fbd38p-1', '0x1.2da5102f69d53p-1', '0x1.2da4bbccc1626p-1'],
    }
    at = [0, 19, 20, 39, 40, 59]
    for name, values in ref.items():
        assert [float(v) for v in getattr(s, name)[at]] == [float.fromhex(v) for v in values], name
