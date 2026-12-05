"""
A pytest plugin that puts a deliberate error into one term of the scaled form
(``EvolvingChannelSolver._hydraulics_scaled``), chosen by the environment
variable BITE, to show which tests of tests/test_scaled_hydraulics.py read
that term:

  S_power    the friction slope's power of eta off by 1e-6: S eta**(-1e-6)
  head       the velocity head times 1 + 1e-6
  lam_power  h / S of the fitted weight times eta**0.5 (lam no longer h / S)
  dry_S      the friction slope with no discharge taken as eta**(-10/3) /
             kappa**2 (sigma 1 in place of 0)

    PYTHONPATH=src:docs/analysis-scaled-depth BITE=<name> python -m pytest -p bite_plugin \
        tests/test_scaled_hydraulics.py
"""
import os

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

_inner = EvolvingChannelSolver._hydraulics_scaled
BITE = os.environ.get("BITE", "")


def _bitten(self, h, Hp, b, Q, B, dry, full):
    out = dict(_inner(self, h, Hp, b, Q, B, dry, full))
    eta, on = out.get("eta"), out.get("h_ref", np.ones(1)) > 0
    if BITE == "S_power":
        out["S"] = out["S"] * eta ** -1e-6
    elif BITE == "head" and full:
        out["head"] = out["head"] * (1.0 + 1e-6)
    elif BITE == "lam_power" and full:
        out["lam"] = out["lam"] * eta ** 0.5
    elif BITE == "dry_S":
        c = self._conveyance_scaled(h, Hp, b, B)
        out["S"] = np.where(on, out["S"], eta ** (-10 / 3.0) / (c["k_c"] + c["k_f"]) ** 2)
    return out


EvolvingChannelSolver._hydraulics_scaled = _bitten
