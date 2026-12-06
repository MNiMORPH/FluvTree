"""
The older stall "fixed width at twice the supply", run again at a held width
now that a filling channel is an error: tests/test_evolving_channel.py's
gravel river at twice its supply (E._net(2.0)), the width held at the width
law's balance at the start, steps of 50 yr, at most 60 s.
Run: PYTHONPATH=src:tests python docs/analysis-small-discharge/held_twice_supply.py
"""
import signal, time, warnings
import numpy as np
import test_evolving_channel as E
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

warnings.simplefilter("ignore")
s = EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST)
s.network.set_segment_field(0, "b_engineered", s.b.copy())
s = EvolvingChannelSolver(s.network, E.GRAVEL, Xi=0.1, width="fixed", resume=True)


def out(*_):
    raise TimeoutError("over 60 s")


signal.signal(signal.SIGALRM, out)
signal.alarm(60)
t, done, note = time.time(), 0, "ran"
try:
    for _ in range(5):
        s.evolve(1, 50 * E.YR)
        done += 1
except Exception as e:                              # noqa: BLE001
    note = type(e).__name__ + ": " + str(e)[:260]
signal.alarm(0)
print(__doc__)
print("nodes %d; steps done %d of 5; %.1f s; %s" % (s._n, done, time.time() - t, note))
H = s.z_f - s.z_t
sup, outflow = s.boundary_fluxes()
print("parts of the last step %s; supply %s, outflow %s m3/s; bank height %.3f..%.3f m; depth %.3f..%.3f m; "
      "thalweg at the head %.3f m, floodplain there %.3f m" % (
          s.last_substeps, np.round(sup, 5), np.round(outflow, 5), H.min(), H.max(), s.h.min(), s.h.max(),
          s.z_t[0], s.z_f[0]))
