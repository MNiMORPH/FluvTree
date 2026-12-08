"""
Step 4: the lagged weights in evolve (trial_evolve.py) on the light Y.
(a) CHECKS. The trial "half" (Psi = I/2) gives the build's coupled residual to the bit at a perturbed state
    of the Beaver Y; the trial "modal" coupled Jacobian against central differences of its residual (Psi
    held, as in the solve), the perturbed state of test_two_flow.py::test_coupled_jacobian_against_differences.
(b) The light Y evolve, 3 steps of 1 yr, width mode "dynamic", from normal flow and from the level raised
    0.5 m (y_test.py's setup): div-fit (divided channel, friction_fit 10/3 given to the solver, no floor),
    div (friction_fit None: evolve's default), two-split (the build: split_weight "fitted", psi_h 1/2),
    lag modal, lag sbar.K. Printed: parts per step, failed solves per step, channels born/erased, wall
    time; at the end phi along the creek and its alternation (y_test.py's measure).
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight:. python y_evolve_trial.py [check|run]
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
import y_test as YT
import trial_evolve as TE


def perturbed(s):
    n = s._n
    k = np.arange(n)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * (1.0 + 0.03 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, zf - zt, s.b) * (1.0 + 0.05 * np.cos(k))
    return zt, zf, h, sig


def check():
    for rise in (None, 0.3):
        net, s = BY.build("two")
        if rise is not None:
            net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
        s._closed = (s.z_f - s.z_t) <= 0
        s._closed_fixed = s._closed.copy()
        n, dt = s._n, 3.15576e5
        zt, zf, h, sig = perturbed(s)
        old = (s.z_t, s.z_f, s.b)
        s._sig_now = sig
        r0 = s._reduced(zt, zf, h, s.b.copy(), old, dt, False)[0]
        TE.attach_evolve(s, "half")
        s._Psi = TE.psi_matrix(s)
        r1 = s._reduced(zt, zf, h, s.b.copy(), old, dt, False)[0]
        print("rise %s: trial 'half' residual less the build's: max %.3e (max |res| %.3e)" % (
            rise, np.max(np.abs(r1 - r0)), np.max(np.abs(r0))))
        s.trial = "modal"
        s._sig = sig.copy()
        s.h = s.h.copy()
        s._Psi = TE.psi_matrix(s)
        _, _, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
        J = J.toarray()
        v = np.concatenate([zt, zf, h, sig])

        def residual(v):
            s._sig_now = v[3 * n:]
            return s._reduced(v[:n], v[n:2 * n], v[2 * n:3 * n], s.b.copy(), old, dt, False)[0]
        Jn = np.zeros_like(J)
        for c in range(4 * n):
            d = 1e-6 * max(abs(v[c]), 1e-3)
            vp, vm = v.copy(), v.copy()
            vp[c] += d
            vm[c] -= d
            Jn[:, c] = (residual(vp) - residual(vm)) / (2 * d)
        s._sig_now = sig
        print("rise %s: trial 'modal' coupled Jacobian against central differences: max |J - Jn| / max |Jn| %.3e" % (
            rise, np.max(np.abs(J - Jn)) / np.max(np.abs(Jn))))


def run():
    runs = (("div-fit", "divided", None, None, 10 / 3), ("div", "divided", None, None, None),
            ("two-split", "two", "fitted", None, None), ("lag modal", "two", None, "modal", None),
            ("lag sbar.K", "two", None, "sbar.K", None))
    for rise in (None, 0.5):
        print("\nevolve, water level at base level:", "normal flow" if rise is None else "+%.1f m" % rise)
        for tag, parts, split, trial, fit in runs:
            if fit is not None:                # as y_test.setup, the solver made with friction_fit
                net, s = BY.build(parts)
                s = BY.E(net, BY.CL, resume=True, flow_parts=parts, friction_fit=fit, **BY.KW)
                if rise is not None:
                    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
            else:
                net, s = YT.setup(parts, rise, None, split)
            if trial is not None:
                TE.attach_evolve(s, trial)
            count = [0, 0]
            newton = s._newton

            def counted(*a, **k):
                r = newton(*a, **k)
                count[0] += 1
                count[1] += int(not r[4])
                return r
            s._newton = counted
            t0, parts_, fails, ev = time.time(), [], [], []
            msg = ""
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
                tag, parts_, fails, ev, time.time() - t0, msg), flush=True)
            if not msg:
                H = s.z_f - s.z_t
                if parts == "two":
                    phi = s._sig * s._geometry_two(s.h, np.maximum(H, 0), s.b, s._Bn)["K_f"] / s._Qn
                else:
                    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(s.h, H, s.b, s._Qn, s._Bn)
                    phi = K_f / (K_c + K_f)
                print("  %11s at 3 yr: creek over banks %s; phi %s; alternation of phi (creek 5-8) %.2e" % (
                    "", np.array2string((s.h - H)[5:10], precision=4), np.array2string(phi[5:10], precision=4),
                    YT.alternation(phi[5:9])), flush=True)


if __name__ == "__main__":
    print(__doc__)
    what = sys.argv[1] if len(sys.argv) > 1 else "check"
    check() if what == "check" else run()
