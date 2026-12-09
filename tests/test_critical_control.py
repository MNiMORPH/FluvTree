"""
The critical-depth control of GraduallyVariedFlow: where the subcritical profile
from downstream has no depth at or above critical, the section is at critical
depth and the profile above it is computed from it.

What each test reads is the quantity the mechanism sets:
- a sill: the depth and Froude number at the crest (the control itself), and the
  energy head of the lake just above it against crest + 1.5 h_c and the half-step
  friction loss between them;
- subcritical flow: the depths and the bed, bit for bit, with the control and
  without it;
- the coupled step with rock: the alluvium stored against the step's fluxes,
  while the crest is a control, and the energy rows' Jacobian there against
  central differences.
"""

import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
G = 9.805
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
Q, B = 200.0, 50.0
H_C = (Q * Q / (G * B * B)) ** (1 / 3.0)          # critical depth, rectangular


def _sill(dx=10.0, z_floor=None, Q_s_0=0.0):
    """One reach of engineered width B: a flat lake floor at 8 m for 1 km, a crest
    node at 12 m, and a slope of 0.02 below it to base level (normal depth there
    is supercritical). Returns the network, the x and the crest's index."""
    x = np.arange(0.0, 2000.0 + 1.0, dx)
    x_bl = x[-1] + dx
    z = np.where(x < 1000.0, 8.0, 12.0 - 0.02 * (x - 1000.0))
    rn = build_network([[]], [[]], x=[x], z=[z], Q=[np.full(x.size, Q)],
                       B=[np.full(x.size, B)], x_bl=x_bl,
                       z_bl=12.0 - 0.02 * (x_bl - 1000.0), Q_s_0=Q_s_0)
    rn.set_segment_field(0, "b_engineered", np.full(x.size, B))
    if z_floor is not None:
        rn.set_segment_field(0, "z_floor", z_floor(x, z))
    return rn, x, int(np.nonzero(x == 1000.0)[0][0])


def test_a_sill_holds_its_lake_at_crest_plus_critical_energy():
    """The crest is a control at critical depth (Froude number one), and the
    lake just above it has the energy head crest + 1.5 h_c plus the half-step
    friction loss to the crest (the step equation from a control); with cells of
    10 m that loss is small, and the lake stands within 0.1 m of crest + 1.5 h_c
    (energy head; its velocity head is under 0.02 m). Without the control the
    profile does not converge and the lake stands meters higher."""
    rn, x, ic = _sill()
    hyd = GraduallyVariedFlow("normal")
    s = FiniteVolumeSolver(rn, SAND, hydraulics=hyd)
    z = np.concatenate(s._pull_z())
    with warnings.catch_warnings():
        warnings.simplefilter("error")                 # converges, no warnings
        h, eq = hyd.solve(z, s._valley_width(z))
    assert abs(h[ic] - H_C) < 1e-9 * H_C, (h[ic], H_C)
    assert abs(eq["froude"][ic] - 1.0) < 1e-9
    assert np.all(eq["froude"] <= 1.0 + 1e-9)           # nothing drawn below h_c
    u = ic - 1
    L = hyd._L[u]
    head_lake = z[u] + h[u] + (Q / (B * h[u])) ** 2 / (2 * G)
    loss = 0.5 * (eq["S_f"][u] + eq["S_f"][ic]) * L
    assert abs(head_lake - (z[ic] + 1.5 * H_C + loss)) < 1e-8
    assert abs(head_lake - (z[ic] + 1.5 * H_C)) < 0.1, head_lake


def test_subcritical_profiles_and_beds_are_unchanged_bit_for_bit():
    """A backwater reach that stays subcritical (largest Froude number below
    0.6), solved and stepped with the control and without it: the same depths and
    the same bed, bit for bit (the rounded min is exact outside its band)."""
    def run(band):
        x = np.arange(0.0, 40e3 + 1.0, 2e3)
        x_bl = x[-1] + 2e3
        rn = build_network([[]], [[]], x=[x], z=[1.5e-4 * (x_bl - x)],
                           Q=[np.full(x.size, 12000.0)], B=[np.full(x.size, 1500.0)],
                           x_bl=x_bl, z_bl=0.0, Q_s_0=0.2)
        hyd = GraduallyVariedFlow(25.0)
        hyd.critical_band = band
        s = FiniteVolumeSolver(rn, SAND, hydraulics=hyd)
        z = np.concatenate(s._pull_z())
        h0, eq = hyd.solve(z, s._valley_width(z))
        s.evolve(nt=3, dt=3e8)
        return h0, eq["froude"].max(), rn.get_segment_field(0, "z"), hyd.h
    h0, fr, z, h = run(GraduallyVariedFlow.critical_band)
    h0_off, _, z_off, h_off = run(None)
    assert fr < 0.6
    assert np.array_equal(h0, h0_off)
    assert np.array_equal(z, z_off) and np.array_equal(h, h_off)


def _sill_with_rock():
    """The sill reach on rock: rock at the surface at the crest, 0.3 m of cover
    on the slope below it (cut at K = 1e-8), deep rock under the lake."""
    def floor(x, z):
        return np.where(x < 1000.0, z - 50.0, np.where(x == 1000.0, z, z - 0.3))
    rn, x, ic = _sill(dx=50.0, z_floor=floor, Q_s_0=0.01)
    hyd = GraduallyVariedFlow("normal")
    s = FiniteVolumeSolver(rn, SAND, floor_scale=0.5, rock_K=1e-8, rock_m=0.5,
                           hydraulics=hyd)
    return rn, s, hyd, ic


def test_coupled_rock_step_conserves_alluvium_with_a_control_at_the_crest():
    """Backward-Euler steps (history dropped before each) of the bed, the rock
    and the depths together, with the crest at critical depth: the change of
    the alluvium stored equals dt (in - out), with the fluxes of the bed at the
    step's end. (Newton reaches 3e-11 m here and stops at the rounding floor,
    so the test tolerance is 1e-10 m; without the control it does not converge,
    residual 460 m after 50 iterates.)"""
    rn, s, hyd, ic = _sill_with_rock()
    dt = 3e6
    errors, cut = [], []
    for _ in range(3):
        z, z_r = (np.concatenate([rn.get_segment_field(0, f)]) for f in ("z", "z_floor"))
        V0 = float(np.sum(s.cell_length * (s.geometry.storage_volume(z)
                                           - s.geometry.storage_volume(z_r))))
        s._zold2 = None
        with warnings.catch_warnings():
            warnings.simplefilter("error")             # Newton converges
            s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False)
        q_in, q_out = s.boundary_fluxes()
        z1, z_r1 = rn.get_segment_field(0, "z"), rn.get_segment_field(0, "z_floor")
        V1 = float(np.sum(s.cell_length * (s.geometry.storage_volume(z1)
                                           - s.geometry.storage_volume(z_r1))))
        errors.append((V1 - V0 - dt * (q_in - q_out)) / (dt * max(q_in, q_out)))
        cut.append(np.max(z_r - z_r1))
        assert abs(hyd.froude[ic] - 1.0) < 1e-9        # the crest is a control
    assert min(cut) > 0.0                               # the rock is being cut
    assert np.max(np.abs(errors)) < 1e-8, errors


def test_energy_rows_jacobian_with_controls_matches_central_differences():
    """At depths near the solution over the sill (controls at the crest and on
    the slope below it, the band in places), the derivatives of the energy rows
    by the depths, here and below, against central differences."""
    rn, x, ic = _sill(dx=50.0)
    hyd = GraduallyVariedFlow("normal")
    s = FiniteVolumeSolver(rn, SAND, hydraulics=hyd)
    z = np.concatenate(s._pull_z())
    Bn = s._valley_width(z)
    h, _ = hyd.solve(z, Bn)
    h = h * (1 + 0.002 * np.random.default_rng(3).standard_normal(h.size))
    eq = hyd.step_equations(z, h, Bn)
    n = h.size
    J = np.zeros((n, n))
    J[np.arange(n), np.arange(n)] += eq["dG_dh"]
    J[eq["i_in"], eq["d_in"]] += eq["dG_dhd"]
    Jfd = np.zeros((n, n))
    for k in range(n):
        d = 1e-7 * h[k]
        hp, hm = h.copy(), h.copy()
        hp[k] += d; hm[k] -= d
        Jfd[:, k] = (hyd.step_equations(z, hp, Bn)["G"]
                     - hyd.step_equations(z, hm, Bn)["G"]) / (2 * d)
    c = h - (Q / (B * h)) ** 2 / G
    assert np.sum(np.abs(c) < 1e-2 * H_C) > 5          # controls in the state
    row = np.maximum(np.abs(Jfd).max(axis=1, keepdims=True), 1e-300)
    err = np.abs(J - Jfd) / row
    assert err.max() < 1e-4, (np.unravel_index(err.argmax(), err.shape), err.max())
