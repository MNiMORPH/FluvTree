"""
The diffusion solver's sand path against stored SRLP profiles (a golden test: SRLP
need not be installed).

The reference ``tests/golden/srlp_reference.npz`` was written once by
``tests/golden/generate_srlp_reference.py`` from SRLP's single-channel
``LongProfile`` (its git commit, the inputs and the date are stored in the file).
The river is SRLP's ``Simple_Qs`` example, that of ``tests/test_srlp_benchmark.py``.

What each test reads is what the solver sets: the bed elevation ``z`` it writes
back to the network, against SRLP's ``z`` at the same nodes.

- the steady profile (and, exactly, the transport coefficient ``k_Qs``);
- the profiles at five times after the supply is doubled;
- the profiles at five times after base level falls by 10 m.

The two codes discretize the same equation differently (SRLP's two-cell centered
slope at nodes, FluvTree's conductance on faces), and the difference shrinks
as the grid is refined (docs/analysis-golden-tests/REPORT.md); at this grid it is
under 1 cm on a relief of 42 m and changes of 10 to 22 m. The reference is
time-converged (steps of 1e6 s); FluvTree is run with its own BDF2 at steps of
1e8 s, at which its time error is below that spatial difference.
"""

import os

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

_REF = np.load(os.path.join(os.path.dirname(__file__), "golden", "srlp_reference.npz"))
DT = 1.0e8          # s, FluvTree's step in the transients
ATOL = 1.0e-2       # m; a proposal: the largest difference measured is 9.05e-3 m


def _closure():
    return SandClosure(D=float(_REF["D"]), n=float(_REF["n"]),
                       tau_crit_bank=float(_REF["tau_crit_bank"]))


def _network(z, Q_s_0, z_bl):
    x = _REF["x"]
    return build_network(
        [[]], [[]], x=[x.copy()], z=[np.array(z, float)], Q=[_REF["Q"].copy()],
        B=[_REF["B"].copy()], S0=float(_REF["S0"]), x_bl=float(_REF["x_bl"]),
        z_bl=z_bl, Q_s_0=Q_s_0)


def test_sand_steady_profile_matches_stored_srlp():
    closure = _closure()
    assert closure.k_Qs == float(_REF["k_Qs"])            # the same transport law, exactly
    assert closure.lambda_p == float(_REF["lambda_p"])
    x = _REF["x"]
    rn = _network(float(_REF["S0"]) * (float(_REF["x_bl"]) - x),
                  float(_REF["Q_s_0"]), float(_REF["z_bl"]))
    DiffusionSolver(rn, closure).evolve(nt=200, dt=1e13, tol=1e-4)
    z = np.asarray(rn.get_segment_field(0, "z"))
    np.testing.assert_allclose(z, _REF["steady__z"], rtol=0, atol=ATOL)


@pytest.mark.parametrize("case", ["supply", "baselevel"])
def test_sand_transient_profiles_match_stored_srlp(case):
    """From SRLP's steady profile, the supply doubled (``supply``) or base level
    lowered by 10 m (``baselevel``) at t = 0; FluvTree's profile at each stored
    time against SRLP's."""
    Q_s_0 = float(_REF["Q_s_0"]) * (float(_REF["supply_factor"]) if case == "supply" else 1.0)
    z_bl = -float(_REF["dz_bl"]) if case == "baselevel" else 0.0
    rn = _network(_REF["steady__z"], Q_s_0, z_bl)
    solver = DiffusionSolver(rn, _closure())
    t = 0.0
    for k, T in enumerate(_REF["T_out"]):
        n = int(round((T - t) / DT))
        solver.evolve(n, DT)
        t += n * DT
        z = np.asarray(rn.get_segment_field(0, "z"))
        np.testing.assert_allclose(z, _REF["%s__z" % case][k], rtol=0, atol=ATOL,
                                   err_msg="%s at t = %g s" % (case, T))
    # the profile did move: the comparison is not of two copies of the start
    assert np.max(np.abs(z - _REF["steady__z"])) > 9.0
