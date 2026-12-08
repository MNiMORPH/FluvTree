"""
Case E with the relief floor: does the end state converge with step length?
(docs/analysis-relief-floor/NOTES.md)

    python docs/analysis-relief-floor/compare.py RUN_DIR S B_R K_REF K [K ...]

Reads RUN_DIR/E_s<S>_b<B_R>_K<K>_n31.npz (trial.py) and, for the floor off, the
reference's runs docs/analysis-newton-failures/reference_out/E_K<K>.npz (today's
code, no relief, same case and steps) and their birth times E_birth_times.txt.

Columns, every one defined here:
  dz_t max [m] (node)  max over all nodes of |z_t(K) - z_t(K_REF)| at the end of the
                       12 steps (60 yr), and the node where it is
  dz_t med [m]         median over all nodes of the same
  dz_f max, med        the same for the floodplain z_f
  db max, med          the same for the width b
  parts                parts accepted over the run (the solver's last_substeps summed)
  failed               Newton solves that did not converge (each is retaken shorter)
  wall [s]             wall time of the run (runs were in parallel, up to 8 at once)
Growth up the tributary (stripped nodes 31-61; 61 at the junction):
  t_up [yr]            floor on: end of the first part after which the node's bank
                       height exceeds 10 s; floor off: the birth time of its channel
                       (E_birth_times.txt, the reference's events.py)
  reversals            adjacent pairs (j, j + 1) of stripped nodes in which the upper
                       node j reaches it before the lower node j + 1 (t_up[j] <
                       t_up[j + 1]); 0 for a front that moves up node by node; the
                       alternate-node pattern of the floor-off runs gives many
  max |t_up - t_up(K_REF)| [yr] over the stripped nodes
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "..", "analysis-newton-failures", "reference_out")


def load_on(d, s, b, K):
    f = np.load(os.path.join(d, "E_s%s_b%s_K%d_n31.npz" % (s, b, K)))
    return dict(z_t=f["z_t"][-1], z_f=f["z_f"][-1], b=f["b"][-1], t_up=f["t_up"],
                parts=int(f["parts"]), failed=int(f["failed"]), wall=float(f["wall"]))


def births_off():
    out = {}
    lines = open(os.path.join(REF, "E_birth_times.txt")).read().splitlines()
    Ks = [int(k) for k in lines[0].split("K = [")[1].split("]")[0].split(",")]
    rows = [ln.split() for ln in lines if ln.startswith("node")]
    t = np.array([[float(v) for v in r[2:]] for r in rows])
    for i, K in enumerate(Ks):
        out[K] = t[:, i]
    return out


def load_off(K, births):
    f = np.load(os.path.join(REF, "E_K%d.npz" % K))
    return dict(z_t=f["z_t"], z_f=f["z_f"], b=f["b"], t_up=births.get(K),
                parts=int(f["parts"]), failed=int(f["failed"]), wall=float(f["wall"]))


def diff(a, b):
    d = np.abs(a - b)
    k = int(np.argmax(d))
    return "%7.4f (%2d) %8.2e" % (d[k], k, np.median(d))


def reversals(t):
    if t is None:
        return "  -"
    return "%3d" % int(np.sum(t[:-1] < t[1:]))


def table(name, runs, Kref):
    ref = runs[Kref]
    print("\n== %s, against K = %d" % (name, Kref))
    print("    K   dz_t max (node)  med    dz_f max (node)  med    db max (node)    med     "
          "parts failed  wall  reversals  max|dt_up|")
    for K in sorted(runs):
        r = runs[K]
        dt = ("%6.2f" % np.nanmax(np.abs(r["t_up"] - ref["t_up"]))
              if r["t_up"] is not None and ref["t_up"] is not None else "     -")
        print("%5d  %s  %s  %s  %6d %5d %6.1f   %s       %s"
              % (K, diff(r["z_t"], ref["z_t"]), diff(r["z_f"], ref["z_f"]),
                 diff(r["b"], ref["b"]), r["parts"], r["failed"], r["wall"],
                 reversals(r["t_up"]), dt))


def main():
    d, s, b, Kref = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    Ks = [int(k) for k in sys.argv[5:]]
    print(__doc__.split("Columns,")[1].split('"""')[0])
    on = {K: load_on(d, s, b, K) for K in set(Ks + [Kref])}
    table("floor on, s = %s m, b_r = %s" % (s, b), on, Kref)
    births = births_off()
    off = {K: load_off(K, births) for K in set(Ks + [Kref])
           if os.path.exists(os.path.join(REF, "E_K%d.npz" % K))}
    if Kref in off:
        table("floor off (reference_out, today's code, no relief)", off, Kref)
    print("\nt_up [yr] by stripped node (31 at the top, 61 at the junction):")
    print("node " + " ".join("on K%-5d" % K for K in sorted(on))
          + " " + " ".join("off K%-4d" % K for K in sorted(off)))
    for i in range(31):
        print("%4d " % (31 + i) + " ".join("%8.3f" % on[K]["t_up"][i] for K in sorted(on))
              + " " + " ".join("%8.3f" % (off[K]["t_up"][i] if off[K]["t_up"] is not None
                                           else np.nan) for K in sorted(off)))


if __name__ == "__main__":
    main()
