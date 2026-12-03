"""
The diffusion solver's gravel path through a transient, against stored GRLP
profiles (a golden test: GRLP need not be installed).

The reference ``tests/golden/grlp_transient_reference.npz`` was written once by
``tests/golden/generate_grlp_transient_reference.py`` from GRLP at a fixed commit
(stored in the file), on the topologies of ``tests/gravel_river/topologies.py``,
starting from the steady states of ``tests/gravel_river/reference.npz``: a fall of
base level (every topology) or a doubled supply at every head (one channel and
the asymmetric confluence), BDF2 at steps of 10 yr.

What each test reads is what the solver sets: the bed elevation ``z`` it writes
back to the network, on every segment, against GRLP's at the end of each of five
intervals. :class:`DiffusionSolver` assembles GRLP's network equations, so the two
agree to rounding. GRLP starts each ``evolve`` call with one backward-Euler step;
the test does the same by starting a new solver on the network for each interval
(a new solver has no history), so the two integrate the same steps.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "gravel_river"))
from topologies import SPECS, widths, S0, Z_BL          # noqa: E402

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.gravel import GravelClosure

_GOLDEN = os.path.dirname(__file__)
_REF = np.load(os.path.join(_GOLDEN, "golden", "grlp_transient_reference.npz"))
_STEADY = np.load(os.path.join(_GOLDEN, "gravel_river", "reference.npz"))
ATOL = 1.0e-9       # m; a proposal: the largest difference measured is 9.663e-13 m

CASES = [(case, name) for case, name in
         [k.split("__")[:2] for k in _REF.files if k.endswith("__z")]]


def _steady(name):
    return np.split(_STEADY["%s__z" % name],
                    np.cumsum(_STEADY["%s__lengths" % name])[:-1])


@pytest.mark.parametrize("case, name", CASES)
def test_gravel_transient_matches_stored_grlp(case, name):
    spec = SPECS[name]
    n_heads = sum(1 for u in spec["up"] if not u)
    head_S0 = S0 * (float(_REF["supply_factor"]) ** (6 / 7.0) if case == "supply" else 1.0)
    z_bl = Z_BL - (float(_REF["dz_bl"]) if case == "baselevel" else 0.0)
    rn = build_network(spec["up"], spec["down"], spec["x"], _steady(name), spec["Q"],
                       widths(spec), [head_S0] * n_heads, spec["x_bl"], z_bl)
    stored = _REF["%s__%s__z" % (case, name)]
    for k, n in enumerate(_REF["chunks"]):
        DiffusionSolver(rn, GravelClosure()).evolve(
            int(n), float(_REF["dt"]), tol=float(_REF["picard_tol"]))
        z = np.hstack([rn.get_segment_field(s, "z") for s in rn.segment_ids])
        np.testing.assert_allclose(z, stored[k], rtol=0, atol=ATOL,
                                   err_msg="%s / %s, interval %d" % (case, name, k))
    # the profile did move
    assert np.max(np.abs(z - _STEADY["%s__z" % name])) > 8.0
