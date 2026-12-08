"""Step 3: the cap (``_bed_cap``, form "depth": no part may change a node's channel bed by more than
the cap times its depth at the part's start). One 0.1-yr step under the cap against 0.1 yr in 200
steps (cap off; results/<case>_<method>_200.pkl of diag_parts.py): max |difference| over the nodes
reported, flips, parts accepted, parts taken again (cuts), wall time. max_parts=None (the default
limit of 100 parts would stop the smaller caps). Caps 0.1 (HEC-6's 10 % of depth), 0.05, 0.02.
Run: python cap_measure.py   (8 processes)
"""
import os, sys, pickle, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import instrument as I
from diag_parts import CASES, METHODS, OUT, tag
np.set_printoptions(precision=4, suppress=True, linewidth=220)
CAPS = [0.1, 0.05, 0.02]


def job(a):
    c, m, cap = a
    path = os.path.join(OUT, "cap%g_" % cap + tag(c, m, 1) + ".pkl")
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    s, k = I.case(c, m)
    s._bed_cap, s._bed_cap_form, s.max_parts = cap, "depth", None
    z0 = s.z_t.copy()
    t0 = time.time()
    try:
        s.evolve(1, 0.1 * I.YR)
        o = dict(dz=(s.z_t - z0)[k], parts=s.last_substeps, cuts=s.last_bed_cuts,
                 lengths=np.array(s.last_substep_lengths) / I.YR, error=None)
    except Exception as e:
        o = dict(error=str(e)[:200])
    o.update(c=c, m=m, cap=cap, time=time.time() - t0)
    pickle.dump(o, open(path, "wb"))
    return o


if __name__ == "__main__":
    print(__doc__)
    jobs = [(c, m, cap) for cap in CAPS[::-1] for c in CASES for m in METHODS]
    with Pool(8) as p:
        res = p.map(job, jobs, chunksize=1)
    R = {(o["c"], o["m"], o["cap"]): o for o in res}
    print("case      method  cap    err_max  flips  parts  cuts   time  least part [yr]  dz")
    for c in CASES:
        for m in METHODS:
            ref = pickle.load(open(os.path.join(OUT, tag(c, m, 200) + ".pkl"), "rb"))
            one = pickle.load(open(os.path.join(OUT, tag(c, m, 1) + ".pkl"), "rb"))
            print("%-9s %-6s off   %7.4f  %5d  (one step, cap off; ref dz %s, flips %d)" % (
                c, m, np.max(np.abs(one["dz"] - ref["dz"])), I.flips(one["dz"]), ref["dz"], I.flips(ref["dz"])))
            for cap in CAPS:
                o = R[(c, m, cap)]
                if o["error"]:
                    print("%-9s %-6s %-5g FAILED %s" % (c, m, cap, o["error"][:90]))
                    continue
                print("%-9s %-6s %-5g %7.4f  %5d  %5d  %4d  %5.1f  %.2e  %s" % (
                    c, m, cap, np.max(np.abs(o["dz"] - ref["dz"])), I.flips(o["dz"]), o["parts"],
                    o["cuts"], o["time"], o["lengths"].min(), o["dz"]))
