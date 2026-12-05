"""
Whole steps of the evolving channel under numpy.errstate(all="raise",
under="ignore"): the confluence of tests/test_discharge_each_step.py, one step
of 20 yr with its discharge (errors ignored), then tributary 1 at f of its own
and one step under the errstate, with and without the fitted weight. Prints
where the first floating-point error is raised, or that none was.

    PYTHONPATH=src:tests python raise_run.py
"""
import traceback
import warnings

import numpy as np

from test_discharge_each_step import _confluence, _tributary_at, _channel, _quiet, YR

for fit in (None, 10.0 / 3.0):
    for f in (1e-12, 0.0):
        net = _confluence()
        s = _channel(net, friction_fit=fit)
        _quiet(s.evolve, 1, 20 * YR)
        _tributary_at(net, f)
        try:
            with warnings.catch_warnings(), np.errstate(all="raise", under="ignore"):
                warnings.simplefilter("ignore")
                s.evolve(1, 20 * YR)
            print("friction_fit %s, f = %g: no floating-point error; parts %d"
                  % (fit, f, s.last_substeps))
        except FloatingPointError as err:
            tb = traceback.extract_tb(err.__traceback__)[-1]
            print("friction_fit %s, f = %g: %s at %s:%d  %s"
                  % (fit, f, err, tb.filename.split("/")[-1], tb.lineno, tb.line))
