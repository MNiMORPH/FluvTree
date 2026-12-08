"""
One valley-wall cap for both long-profile solvers.

The rule (TransportClosure.width_and_flux_in_valley): the channel width is the
self-formed width limited to the valley width, and the flux is that of the regime the
width puts the channel in. What each test reads:
- the flux on every face of one bed from each solver's own code, DiffusionSolver
  (width_mode="capped") and FiniteVolumeSolver (valley_confined=True): the same numbers,
  bit for bit, for sand and gravel, with and without the hydraulic radius;
- the closure's capped flux in a valley narrower than the self-formed channel where,
  with the hydraulic radius, the wall-bound flux is the smaller one: the wall-bound
  flux, not the larger (the diffusion solver's former rule).
"""

import copy

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure


def _confluence(S, Q, B):
    xa = np.linspace(0, 20e3, 21); xb = np.linspace(0, 15e3, 16); xm = np.linspace(21e3, 60e3, 40)
    z = lambda x: S * (61e3 - x) + 0.3 * np.sin(x / 3e3)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xa, xb, xm],
                         z=[z(xa), z(xb) + 3, z(xm)],
                         Q=[np.full(21, Q), np.full(16, Q / 2), np.full(40, 1.5 * Q)],
                         B=[np.full(21, B), np.full(16, 0.5 * B), np.geomspace(B, 0.01 * B, 40)],
                         S0=[S, 1.3 * S], x_bl=61e3, z_bl=0.0)


@pytest.mark.parametrize("closure, S, Q, B", [
    (SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0), 2e-4, 3000., 3000.),
    (SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True), 2e-4, 3000., 3000.),
    (GravelClosure(D=0.03), 2e-3, 300., 300.),
    (GravelClosure(D=0.03, hydraulic_radius=True), 2e-3, 300., 300.),
])
def test_both_solvers_carry_the_same_flux_on_every_face(closure, S, Q, B):
    rn = _confluence(S, Q, B)
    dv = DiffusionSolver(copy.deepcopy(rn), closure, width_mode="capped")
    fv = FiniteVolumeSolver(copy.deepcopy(rn), closure)
    z = np.concatenate(dv._pull_z())
    S_f, B_f = dv._face_slope_width(z)
    live = (dv._fu >= 0) & (S_f > 0)
    wall = fv.face_state(z)["wall_bound"]
    assert wall.any() and not wall.all()              # both regimes on this bed
    assert np.array_equal(dv._face_flux_law(dv._fQ[live], S_f[live], B_f[live]),
                          fv._fluxes(z)[live])


def test_a_narrow_valley_holds_the_channel_at_its_walls_with_the_hydraulic_radius():
    sand = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True)
    Q, S = 10.0, 2e-4
    B = 0.63 * sand.channel_width(Q, S)               # 9.25 m; self-formed 14.69 m
    wall = sand.sediment_discharge_fixed_width(Q, S, B)
    assert wall < sand.sediment_discharge(Q, S)       # 1.4144e-4 < 1.4162e-4 m3/s
    assert sand.sediment_discharge_capped(Q, S, B) == wall
    assert sand.effective_channel_width(Q, S, B) == B
