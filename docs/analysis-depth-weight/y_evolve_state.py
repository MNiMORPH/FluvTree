"""
The light Y evolve (as y_evolve_trial.py run) with the build's fitted depth weight STATE-DEPENDENT in evolve
(trial_evolve_state.py: S_bar, psi_h of h / (kappa S), psi_s of lambda; the smallest step).
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight:. python y_evolve_state.py
"""
import time, warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
import y_test as YT
import trial_evolve_state as TS

print(__doc__)
for rise in (None, 0.5):
    print("\nevolve, water level at base level:", "normal flow" if rise is None else "+%.1f m" % rise)
    net, s = YT.setup("two", rise, None, "fitted")
    TS.attach_state(s)
    count = [0, 0]
    newton = s._newton

    def counted(*a, **k):
        r = newton(*a, **k)
        count[0] += 1
        count[1] += int(not r[4])
        return r
    s._newton = counted
    t0, parts_, fails, ev, msg = time.time(), [], [], [], ""
    for k in range(3):
        c1 = count[1]
        try:
            s.evolve(1, BY.YR)
        except Exception as e:
            msg = "step %d FAILED: %s: %s" % (k + 1, type(e).__name__, str(e)[:80])
            break
        parts_.append(s.last_substeps)
        fails.append(count[1] - c1)
        ev.append((s.last_births, s.last_erased))
    print("  %-11s parts %s failed solves %s born/erased %s %.1f s %s" % (
        "state fit", parts_, fails, ev, time.time() - t0, msg), flush=True)
    if not msg:
        H = s.z_f - s.z_t
        phi = s._sig * s._geometry_two(s.h, np.maximum(H, 0), s.b, s._Bn)["K_f"] / s._Qn
        print("  %11s at 3 yr: creek over banks %s; phi %s; alternation of phi (creek 5-8) %.2e" % (
            "", np.array2string((s.h - H)[5:10], precision=4), np.array2string(phi[5:10], precision=4),
            YT.alternation(phi[5:9])), flush=True)
