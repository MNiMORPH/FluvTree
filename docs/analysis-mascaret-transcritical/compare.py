"""MASCARET's transcritical kernel at steady state against the stored mixed-regime
reference, for every mascaret_<bed>_<length>_dx<dx>*.json in this directory.

Inputs and their roles:
  mascaret_*.json (run_mascaret.py)    MASCARET: x, z_bed, depth at its sections, settings
  ../analysis-partial-inertia/reference/ref_<bed>_<length>.npz
                                       reference: xr [m], hr [m] on nodes 2 m apart, jumps [m]
                                       (standard step, mixed regime; fixed_bed.reference)
The reference is read at MASCARET's sections; every section must lie on a
reference node (asserted, 1e-6 m), so nothing is interpolated.  No section is
left out of "max"; "far500" and "far100" leave out the sections named below.

Parameters: break at x_break = length / 2 (run settings); critical depth
hc = (q**2 / g)**(1/3) with q = 1 m2/s and g = 9.805 (the reference's g; MASCARET's
own g is 9.81), used only to locate jumps.

Columns:
  run       bed, length [m], spacing dx [m], and _s<f> (start at f times normal depth) or _c<n> (Courant number n)
  n         number of MASCARET sections compared
  steady    yes if the largest change of depth per chunk of model time stayed below 1e-7 m for 12 chunks in a row
            (a chunk is a quarter of the length over the slower normal velocity); NO if 60 chunks passed without that.
            The profile compared is that at the end of the run's QUIETEST chunk (see dh_min, dh_12, wobble below)
  max       largest |h_MASCARET - h_ref| / h_ref over all sections [-]
  x_max     x of that section [m]
  far500    the same over sections more than 500 m from the break and (bed "jump") from the reference's jump
  far100    the same with 100 m
  n500,n100 number of sections kept in far500 and far100
  jump_ref  x of the reference's jump [m] (first node at or above hc after a node below it), or none
  jump_M    the same rule applied to MASCARET's depths at its sections
  below     x of MASCARET's last section below hc before jump_M [m] (jump_M - dx)
  Qdev      largest |Q - 100| / 100 at MASCARET's sections [-]
Run: python3 compare.py > compare_output.txt"""
import glob, json, os, re
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
ref_dir = os.path.join(here, "..", "analysis-partial-inertia", "reference")
print(__doc__)
G, q = 9.805, 1.0
hc = (q * q / G) ** (1 / 3.0)
print("hc = %.6f m" % hc)
key = lambda f: (lambda m: (["uniform", "break", "jump"].index(m.group(1)), int(m.group(2)), float(m.group(3)), m.group(4)))(
    re.match(r"mascaret_([a-z]+)_(\d+)_dx([\d.]+)(.*)\.json", os.path.basename(f)))
fmt = "%-26s %5s %6s %9s %8s %9s %9s %5s %5s %9s %9s %9s %8s"
print(fmt % ("run", "n", "steady", "max", "x_max", "far500", "far100", "n500", "n100", "jump_ref", "jump_M", "below", "Qdev"))
detail = []
for f in sorted(glob.glob(os.path.join(here, "mascaret_*.json")), key=key):
    d = json.load(open(f)); s = d["settings"]
    r = np.load(os.path.join(ref_dir, "ref_%s_%d.npz" % (d["bed"], int(d["length"]))))
    x, h = np.array(d["x"]), np.array(d["depth"])
    k = np.rint((x - r["xr"][0]) / (r["xr"][1] - r["xr"][0])).astype(int)
    assert np.abs(r["xr"][k] - x).max() < 1e-6
    ref = r["hr"][k]
    err = np.abs(h - ref) / ref
    i = int(np.argmax(err))
    far = {}
    for w in (500.0, 100.0):
        keep = np.abs(x - s["x_break"]) > w
        for xj in r["jumps"]:
            keep &= np.abs(x - xj) > w
        far[w] = (err[keep].max() if keep.any() else np.nan, int(keep.sum()))
    fast = h < hc - 1e-9
    jm = x[1:][fast[:-1] & ~fast[1:]]; below = x[:-1][fast[:-1] & ~fast[1:]]
    js = lambda a: ", ".join("%.0f" % v for v in a) or "none"
    name = os.path.basename(f)[9:-5]
    print(fmt % (name, x.size, "yes" if s["steady"] else "NO", "%.2e" % err[i], "%.0f" % x[i], "%.2e" % far[500.0][0], "%.2e" % far[100.0][0],
                 far[500.0][1], far[100.0][1], js(r["jumps"]), js(jm), js(below),
                 "%.1e" % (np.abs(np.array(d["discharge"]) - s["Q"]).max() / s["Q"])))
    detail.append((name, s, x, h, ref, d))
print("""
Run settings and normal depths. Columns:
  run       as above
  bc_up, bc_down   MASCARET's boundary types (1 Q; 8 Q and level of normal depth; 6 free outflow; 2 level of normal depth)
  Cou       Courant number asked for (variable time step); dt [s] the last time step
  t_model   model time marched [s]; chunk [s]
  dh_min    largest change of depth over the chunk that ends at the stored profile [m]
  dh_12     largest change of depth per chunk over the last 12 chunks [m]
  wobble    largest |depth at the end of the run - stored depth| [m]
  wall      run time [s]
  hn_up, hn_dn   depth in MASCARET at the head (x = 0) and at the outlet (x = length) [m]
  ref_up, ref_dn the reference's depth at the same two nodes [m]
  rel_up, rel_dn (MASCARET - reference) / reference there [-]""")
fmt = "%-26s %5s %7s %4s %7s %8s %8s %8s %8s %7s %6s %9s %9s %9s %9s %9s %9s"
print(fmt % ("run", "bc_up", "bc_down", "Cou", "dt", "t_model", "dh_min", "dh_12", "wobble", "chunk", "wall", "hn_up", "ref_up", "rel_up", "hn_dn", "ref_dn", "rel_dn"))
for name, s, x, h, ref, d in detail:
    print(fmt % (name, re.search(r"type (\d)", s["upstream_bc"]).group(1), re.search(r"type (\d)", s["downstream_bc"]).group(1),
                 "%g" % s["courant"], "%.3f" % s["dt_last_s"], "%.0f" % s["model_time_s"], "%.1e" % s["change_of_depth_over_the_stored_profiles_chunk_m"], "%.1e" % s["largest_change_of_depth_per_chunk_over_the_last_12_chunks_m"],
                 "%.1e" % s["max_abs_depth_last_minus_depth_m"],
                 "%.0f" % s["chunk_s"], "%.1f" % s["wall_time_s"], "%.6f" % h[0], "%.6f" % ref[0], "%+.1e" % ((h[0] - ref[0]) / ref[0]),
                 "%.6f" % h[-1], "%.6f" % ref[-1], "%+.1e" % ((h[-1] - ref[-1]) / ref[-1])))
print("""
Profiles near the break (finest run of each bed and length). Columns: x [m]; h_M MASCARET's depth [m];
h_ref the reference's depth at the same node [m]; rel = (h_M - h_ref) / h_ref [-]; Q_M MASCARET's discharge [m3/s]""")
seen = set()
for name, s, x, h, ref, d in detail:
    tag = (d["bed"], d["length"])
    if tag in seen or d["bed"] == "uniform" or "_s" in name or "_c" in name:
        continue
    seen.add(tag)
    print("-- " + name)
    Qm = np.array(d["discharge"])
    done = set()
    for off in (-500, -200, -100, -50, -30, -20, -10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10, 20, 30, 50, 100, 200, 500):
        i = int(np.argmin(np.abs(x - (s["x_break"] + off))))
        if i in done:
            continue
        done.add(i)
        print("%8.0f %9.6f %9.6f %+9.2e %9.4f" % (x[i], h[i], ref[i], (h[i] - ref[i]) / ref[i], Qm[i]))
