"""
The face-flux assembly built with numpy (``DiffusionSolver._assemble_faces``) against
the loop it replaces (``_assemble_faces_loop``, kept private as the reference).

What the test reads is what the assembly builds: the sparse matrix (its CSR arrays)
and the right-hand side, and the floor bookkeeping (``_floor_info``), from both
assemblies on the same iterate. They must be equal bit for bit: the numpy version adds
the same terms to each node in the same order and lists the triplets in the loop's
order. Cases: valley and capped widths, a confluence with an uneven valley, a
switched-off tributary (Q = 0), heads by slope and by supply, the tapered floor (the
cover term), and the active-set floor with nodes held on it (bypass), each at the
self-starting step and at a BDF2 step.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
S_EQ = 2e-4
XA = np.arange(0.0, 20e3 + 1.0, 1e3)
XB = np.arange(0.0, 15e3 + 1.0, 1e3)
XM = np.arange(21e3, 60e3 + 1.0, 1e3)
X_BL = 61e3


def _case(mode, floor, head, off):
    z = lambda x: S_EQ * (X_BL - x)                                 # noqa: E731
    # a bed with relief, so that faces of every sign and regime occur
    wig = lambda x: 0.4 * np.sin(x / 2.3e3)                         # noqa: E731
    QB = 0.0 if off else 1500.0
    kw = dict(S0=[S_EQ, 1.3 * S_EQ])
    if head == "Q_s_0":
        kw = dict(Q_s_0=0.3)
    rn = build_network(
        [[], [], [0, 1]], [[2], [2], []], x=[XA.copy(), XB.copy(), XM.copy()],
        z=[z(XA) + wig(XA), z(XB) + (10.0 if off else 3.0) + wig(XB), z(XM) + wig(XM)],
        Q=[np.full(XA.size, 3000.0), np.full(XB.size, QB),
           np.full(XM.size, 3000.0 + QB)],
        B=[np.full(XA.size, 2000.0), np.full(XB.size, 1000.0),
           np.linspace(2500.0, 300.0, XM.size)],
        x_bl=X_BL, z_bl=-0.7, **kw)        # z_bl != 0: the outlet term is seen
    if floor is not None:
        for s, x in zip((0, 1, 2), (XA, XB, XM)):
            zz = rn.get_segment_field(s, "z")
            # trunk floor at the bed's mean line: some nodes above it, some below
            rn.set_segment_field(s, "z_floor", z(x) if s == 2 else zz - 30.0)
    sv = DiffusionSolver(rn, C, width_mode=mode,
                         floor_scale=1.0 if floor == "taper" else None)
    return rn, sv


@pytest.mark.parametrize("bdf2", [False, True])
@pytest.mark.parametrize("off", [False, True])
@pytest.mark.parametrize("head", ["S0", "Q_s_0"])
@pytest.mark.parametrize("floor", [None, "taper", "active"])
@pytest.mark.parametrize("mode", ["valley", "capped"])
def test_numpy_face_assembly_is_the_loop_bit_for_bit(mode, floor, head, off, bdf2):
    rn, sv = _case(mode, floor, head, off)
    Z = sv._pull_z()
    Zf = np.concatenate(Z)
    dt = 5 * 3.15576e7
    time_diag = 1.5 if bdf2 else 1.0
    z_hist = 1.7 * Zf - 0.7 * (Zf + 0.01) if bdf2 else Zf.copy()
    Vhist = sv.geometry.storage_volume(z_hist)
    src = [z + 1e-9 * dt for z in sv._split(z_hist)]
    fl = sv._read_floor()
    active = None
    if floor == "active":
        active = Zf <= fl
        assert 0 < active.sum() < active.size        # some nodes held: bypass occurs
    out = []
    for assemble in (sv._assemble_faces_loop, sv._assemble_faces):
        LHS, RHS = assemble([z.copy() for z in Z], dt, src, time_diag, z_hist, Vhist,
                            fl, active)
        out.append((LHS, RHS, dict(sv._floor_info)))
    (L0, R0, i0), (L1, R1, i1) = out
    if floor == "taper":                              # the cover term is exercised
        kgp = sv._face_terms(Z, dt, src, time_diag, fl, active)[2]
        assert np.count_nonzero(kgp) > 0
    for name in ("indptr", "indices", "data"):
        assert np.array_equal(getattr(L0, name), getattr(L1, name)), name
    assert np.array_equal(R0, R1)
    for key in i0:
        assert np.array_equal(i0[key], i1[key]), key
