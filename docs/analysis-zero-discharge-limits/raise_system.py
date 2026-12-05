"""
The coupled system of the evolving channel, residuals and Jacobian
(``_system``, and ``_energy_rows`` with its Jacobian), evaluated under
numpy.errstate(all="raise", under="ignore") at a state with tributary 1 at f
of its discharge: the confluence of tests/test_discharge_each_step.py, one
step of 20 yr with its discharge, then tributary 1 at f, the flow alone
solved, by a solver that takes up the state; with and without the fitted
weight. (Whole steps with the fitted weight, raise_run.py, did not finish in
15 minutes.) Prints where the first floating-point error is raised, or that
none was and every value is finite.

    PYTHONPATH=src:tests python raise_system.py
"""
import traceback
import warnings

import numpy as np

from test_discharge_each_step import _confluence, _tributary_at, _channel, _quiet, YR

for fit in (None, 10.0 / 3.0):
    s0 = _channel(_confluence(), friction_fit=fit)
    _quiet(s0.evolve, 1, 20 * YR)
    for f in (1e-12, 0.0):
        net = _confluence()
        for seg in range(3):
            for name in ("z", "thalweg", "b", "h", "no_channel", "cut_without_channel"):
                try:
                    net.set_segment_field(seg, name, np.array(s0.network.get_segment_field(seg, name)).copy())
                except KeyError:
                    pass
        _tributary_at(net, f)
        s = _channel(net, resume=True, friction_fit=fit)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            h, _ = s._flow_only(tol=1e-13, max_iter=400)
        b, dt = s.b.copy(), 20 * YR
        try:
            with warnings.catch_warnings(), np.errstate(all="raise", under="ignore"):
                warnings.simplefilter("ignore")
                G, J = s._energy_rows(s.z_t, s.z_f, h, b, True)
                w = s._width(h, s.z_f - s.z_t, b, b, dt)
                res, sec, Jsys = s._system(s.z_t, s.z_f, h, w, s.z_t, s.z_f, b, dt, True)
            ok = all(np.all(np.isfinite(v)) for v in (G, J.data, res, Jsys.data))
            print("friction_fit %s, f = %g: no floating-point error; every value finite: %s"
                  % (fit, f, ok))
        except FloatingPointError as err:
            tb = traceback.extract_tb(err.__traceback__)[-1]
            print("friction_fit %s, f = %g: %s at %s:%d  %s"
                  % (fit, f, err, tb.filename.split("/")[-1], tb.lineno, tb.line))
