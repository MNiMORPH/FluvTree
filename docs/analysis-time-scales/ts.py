"""
Physical time scales per node, from the solver's own quantities, along the K = 1 run
of a case (docs/analysis-time-scales/NOTES.md).

    python docs/analysis-time-scales/ts.py OUT_DIR CASE FLOOR

CASE   C, D (docs/analysis-newton-failures/reference.py) or E (test_dynamic_confluence,
       12 steps of 5 yr)
FLOOR  0: the case as reference.py builds it (no relief, no floor);
       1: floodplain_relief 0.05 m and ``_relief_floor = True`` (as ref_floor.py and
       docs/analysis-relief-floor/trial.py)

At the start and at the end of every step of the case taken at K = 1, for every node
that carries water and has a channel (Q > 0, H = z_f - z_t > 0, b > 0):
  T_w      width's relaxation time [yr]: 1 / (-d(db/dt)/db), db/dt the solver's width
           law (``_section(h, H, b)["dbdt"]``), the derivative at fixed h and H (central,
           +-1e-5 b); only where that derivative is negative (a relaxing width)
  T_wg     width's own change time [yr]: b / |db/dt|
  T_db     bed's diffusive time over one cell [yr]: L^2 / D, L the cell length
           (``_Lcell``), D = (dQs/dS) / ((1 - lambda_p) b), Qs = Qc + Qf the section's
           bed-material discharge and S its friction slope, dQs/dS taken as
           (dQs/dh) / (dS/dh) at the node's discharge, H and b fixed (central, +-1e-5 h);
           storage over the channel's width b (the thalweg moving alone)
  T_dB     the same with storage over the valley's width B (channel and floodplain as one)
  T_cb     time for a bed disturbance to cross one cell [yr]: L / c, c = |dQs/dh| /
           ((1 - lambda_p) b) (a bed raised under a fixed water surface: the depth falls
           by as much; the low-Froude celerity), storage over b
  T_cB     the same over B
  T_fill   time for the channel to fill [yr]: H / (-dH/dt), dH/dt from one solve of
           1e-3 yr on a copy of the state (the solver's own evolve); only where H falls
Prints, at each time, the fastest (smallest) of each with its node, and the lengths of
the parts the solver took in the following step (K = 1). Writes
OUT_DIR/ts_CASE_floorFLOOR.npz with every per-node array (rows: the times) and the
part lengths, and the printed table to stdout.
"""
import copy
import functools
import os
import sys
import warnings

os.environ["NL_STALL"] = "0"
os.environ["NL_SNAP"] = "0"
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "docs", "analysis-newton-failures"))
import newtonlog as NL                           # noqa: E402  (sets the paths)
import numpy as np                               # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS  # noqa: E402

YR = NL.YR
S_R = 0.05
PROBE = 1e-3 * YR
NAMES = ("T_w", "T_wg", "T_db", "T_dB", "T_cb", "T_cB", "T_fill")


def build(name, floor):
    if name in "CD":
        if floor:
            import ref_floor
            T, net, s = ref_floor.build(name, S_R)
        elif name == "C":
            import test_two_flow as T
            net, s = T._beaver_y("two")
            s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
        else:
            import test_discharge_each_step as T
            net = T._valley(2.0)
            s = T._channel(net)
    else:
        import test_dynamic_confluence as T
        net = None
        if floor:
            T.EvolvingChannelSolver = functools.partial(ECS, floodplain_relief=S_R)
        s = T._twin_tributaries_one_without_a_channel(T.NT)
        if floor:
            s._relief_floor = True
    plan = dict(C=[(3, YR, None)], D=[(3, 50 * YR, None), (2, 0.5 * YR, "double")],
                E=[(12, 5 * YR, None)])[name]
    return T, net, s, plan


def scales(s):
    lam = s.lambda_p
    h, b, B = s.h.copy(), s.b.copy(), s._Bn
    H = s.z_f - s.z_t
    L = s._Lcell
    ok = (s._Qn > 0) & (H > 0) & (b > 0) & (h > 0)
    out = {}
    e = 1e-5
    up, dn = s._section(h, H, b * (1 + e))["dbdt"], s._section(h, H, b * (1 - e))["dbdt"]
    d = (up - dn) / (2 * e * b)
    out["T_w"] = np.where(ok & (d < 0), -1.0 / np.where(d < 0, d, -1.0), np.nan) / YR
    r = s._section(h, H, b)["dbdt"]
    out["T_wg"] = np.where(ok & (r != 0), b / np.where(r != 0, np.abs(r), 1.0), np.nan) / YR
    su, sd = s._section(h * (1 + e), H, b), s._section(h * (1 - e), H, b)
    dQ = ((su["Qc"] + su["Qf"]) - (sd["Qc"] + sd["Qf"])) / (2 * e * h)
    dS = (su["S"] - sd["S"]) / (2 * e * h)
    dQdS = np.where(dS != 0, dQ / np.where(dS != 0, dS, 1.0), np.nan)
    for tag, w in (("b", b), ("B", B)):
        D = dQdS / ((1 - lam) * w)
        out["T_d" + tag] = np.where(ok & (D > 0), L ** 2 / np.where(D > 0, D, 1.0), np.nan) / YR
        c = np.abs(dQ) / ((1 - lam) * w)
        out["T_c" + tag] = np.where(ok & (c > 0), L / np.where(c > 0, c, 1.0), np.nan) / YR
    p = copy.deepcopy(s)
    p.evolve(1, PROBE)
    dH = ((p.z_f - p.z_t) - H) / PROBE
    out["T_fill"] = np.where(ok & (dH < 0), H / np.where(dH < 0, -dH, 1.0), np.nan) / YR
    return out


def fastest(a):
    if np.all(np.isnan(a)):
        return "      -      "
    k = int(np.nanargmin(a))
    return "%9.3g (%3d)" % (a[k], k)


def main():
    out, name, floor = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(out, exist_ok=True)
    print(__doc__.split("At the start")[0].strip().splitlines()[0])
    print("case %s, floor %s" % (name, "on, s = %g m" % S_R if floor else "off"))
    rows = {k: [] for k in NAMES}
    times, parts = [], []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        T, net, s, plan = build(name, floor)
        print("cells: L %.4g-%.4g m; B %.4g-%.4g m; lambda_p %.3g; k_w %.4g"
              % (s._Lcell.min(), s._Lcell.max(), s._Bn.min(), s._Bn.max(), s.lambda_p, s.k_w))
        print("   t [yr]  " + " ".join("%-15s" % k for k in NAMES)
              + " next step's parts [yr]: n, min, max")
        t = 0.0
        sched = [(dt, act if i == 0 else None) for n, dt, act in plan for i in range(n)]

        def record(nxt):
            sc = scales(s)
            for k in NAMES:
                rows[k].append(sc[k])
            times.append(t / YR)
            return sc

        for i, (dt, act) in enumerate(sched):
            if act == "double":
                T._double(net)
            sc = record(None)
            s.evolve(1, dt)
            L = np.array(s.last_substep_lengths) / YR
            parts.append(L)
            print("%9.3f  " % (t / YR) + " ".join(fastest(sc[k]) for k in NAMES)
                  + "  %3d %8.3g %8.3g" % (L.size, L.min(), L.max()), flush=True)
            t += dt
        sc = record(None)
        print("%9.3f  " % (t / YR) + " ".join(fastest(sc[k]) for k in NAMES), flush=True)
    np.savez(os.path.join(out, "ts_%s_floor%d.npz" % (name, floor)), t=np.array(times),
             parts=np.array(parts, dtype=object), **{k: np.array(v) for k, v in rows.items()})


if __name__ == "__main__":
    main()
