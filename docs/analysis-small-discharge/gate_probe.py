"""
Does the depth left on the network by a converged step satisfy the flow's energy
equation (``_energy_rows``, the third block of ``_system`` at held bed and
widths) to the step's tolerance (1e-6 m)? If it does wherever the discharge has
not changed, a start of the step's solve that acts only where those rows do not
hold leaves every such run unchanged to the bit.

Runs (the three mobile-bed runs of docs/analysis-energy-refusal/with_and_without.py,
and the network of parts_table.py with every discharge as built, f = 1), each in
both hydraulics forms. After each step (``evolve(1, dt)``): the largest
|energy row| [m] at the state as it stands, with the solver's own ``_take_state``
first (nothing changed on the network); per run the largest over its steps,
and whether the last part of every step converged (no "did not converge"
warning). Then, for parts_table's network after the cut to f, the same quantity
just after the cut (the depth of the old discharge).

    PYTHONPATH=<src>:<tests>:. python gate_probe.py
"""
import warnings

import numpy as np

import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc
import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

print(__doc__)


def runs(form):
    yield "gravel", EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST,
                                          hydraulics_form=form), 20, 50 * E.YR
    r = D.RIVERS["sand"]
    yield "sand", EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                        k_w=D.k_w_for_widening_time(r, 0.07),
                                        hydraulics_form=form), 20, 5 * D.YR
    yield "Y", EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                     k_w=Yc._k_w(0.07), hydraulics_form=form), 10, 25 * D.YR
    yield "trib f=1", EvolvingChannelSolver(Z.network(), Z.GRAVEL, Xi=0.1, k_w=Z.K_W,
                                            hydraulics_form=form), 8, Z.DT


def rows(s):
    s._take_state()
    return float(np.max(np.abs(s._energy_rows(s.z_t, s.z_f, s.h, s.b)[0])))


for form in ("plain", "scaled"):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name, s, nt, dt in runs(form):
            worst, under = rows(s), False
            first = worst
            for _ in range(nt):
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    s.evolve(1, dt)
                under |= any("did not converge" in str(x.message) for x in w)
                worst = max(worst, rows(s))
            print("%-6s %-9s at construction %.3e m; largest after a step %.3e m; "
                  "every step converged %s" % (form, name, first, worst, not under), flush=True)
    for f in (0.5, 1e-3, 1e-9, 0.0):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(Z.network(), Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form)
            s.evolve(2, Z.DT)
            Z.set_trib(s.network, f)
            print("%-6s cut to f = %-6g: largest |energy row| just after the cut %.3e m"
                  % (form, f, rows(s)), flush=True)
