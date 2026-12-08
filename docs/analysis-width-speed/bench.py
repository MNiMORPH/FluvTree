"""
Four representative evolves of the evolving channel, timed, and their end
states saved, for the speed of the width solve (docs/analysis-width-speed).

    python docs/analysis-width-speed/bench.py OUT_DIR [case ...] [--profile]

Cases:
  A  tests/test_scaled_hydraulics.py, tributary switched off, a step of 20 yr
     after the switch, plain and scaled forms (the long-tier test, the case of
     the main session's cProfile)
  B  tests/test_dynamic_confluence.py, a confluence with a doubled supply,
     40 steps of 25 yr (the evolving channel alone; no base model)
  C  tests/test_depth_weight.py, the light Beaver Y, three 1-yr steps with
     depth_weight "modal" and flow_parts "two"
  D  tests/test_discharge_each_step.py, the discharge doubled after three
     steps of 50 yr, then two steps of 0.5 yr (the 37-s case of
     docs/analysis-test-tiers/NOTES.md); the two steps are timed alone

Each case writes OUT_DIR/<case>.npz (z_t, z_f, b, h of every solver it runs)
and prints its wall and CPU times. With --profile, OUT_DIR/<case>.prof as well.
"""

import cProfile
import os
import sys
import time
import warnings

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import numpy as np  # noqa: E402

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402

YR = 3.15576e7


def _state(s):
    return [s.z_t.copy(), s.z_f.copy(), s.b.copy(), s.h.copy()]


def case_A():
    import test_scaled_depth as T
    out, extra = {}, {}
    for form in ("plain", "scaled"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(T._network(100.0, 100.0), T.GRAVEL, Xi=0.1, k_w=4.880e-4,
                                      hydraulics_form=form)
            s.evolve(1, 20 * YR)
            s.network.set_segment_field(1, "Q", np.zeros(20))
            s.network.set_segment_field(2, "Q", np.full(20, 100.0))
            with np.errstate(all="raise", under="ignore"):
                s.evolve(1, 20.0 * YR)
        out[form] = _state(s)
    return out, extra


def case_B():
    import test_dynamic_confluence as T
    rn = T._network(6000.0, 6000.0, 2.0)
    s = EvolvingChannelSolver(rn, T.SAND, Xi=1.0, k_w=T._k_w(1e-6))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(40):
            s.evolve(1, 25 * YR)
    return {"s": _state(s)}, {}


def case_C():
    import test_two_flow as T
    net, s = T._beaver_y("two")
    s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(3):
            s.evolve(1, 3.15576e7)
    return {"s": _state(s)}, {}


def case_D():
    import test_discharge_each_step as T
    net = T._valley(2.0)
    s = T._channel(net)
    T._quiet(s.evolve, 3, 50 * YR)
    T._double(net)
    t0 = time.perf_counter()
    T._quiet(s.evolve, 2, 0.5 * YR)
    return {"s": _state(s)}, {"two_steps_s": time.perf_counter() - t0,
                              "parts": s.last_substeps}


CASES = dict(A=case_A, B=case_B, C=case_C, D=case_D)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    prof = "--profile" in sys.argv
    out_dir, names = args[0], (args[1:] or list(CASES))
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        p = cProfile.Profile() if prof else None
        t0, c0 = time.perf_counter(), time.process_time()
        if p:
            p.enable()
        states, extra = CASES[name]()
        if p:
            p.disable()
            p.dump_stats(os.path.join(out_dir, name + ".prof"))
        wall, cpu = time.perf_counter() - t0, time.process_time() - c0
        flat = {"%s_%s" % (k, f): a for k, v in states.items()
                for f, a in zip(("z_t", "z_f", "b", "h"), v)}
        np.savez(os.path.join(out_dir, name + ".npz"), **flat)
        print("case %s: %.2f s (cpu %.2f s)%s" % (name, wall, cpu, "".join(
            ", %s %s" % (k, ("%.2f" % v) if isinstance(v, float) else v)
            for k, v in extra.items())), flush=True)


if __name__ == "__main__":
    main()
