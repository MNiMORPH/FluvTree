"""The light Y (divided, the fitted weight 10/3, "section") from the solver's start, 200 steps of
0.0005 yr (docs/analysis-section-default/light_y.py's second run): the long evolve with a fitted weight
that is profiled and timed here. Prints the wall time and a sha256 of z_t, z_f, h, b, and saves them to
light_y_<tag>.npz for comparison.  python light_y_evolve.py <tag> [profile-file]"""
import hashlib, os, sys, time, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
import test_two_flow as T
import test_bed_odd_even as B

tag = sys.argv[1]
net, s = T._beaver_y("divided")
s._friction_fit = 10.0 / 3.0
assert s._fit_length == "section"
t0 = time.perf_counter()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    if len(sys.argv) > 2:
        import cProfile
        cProfile.run("s.evolve(200, 0.1 * B.YR / 200)", sys.argv[2])
    else:
        s.evolve(200, 0.1 * B.YR / 200)
t = time.perf_counter() - t0
hs = hashlib.sha256()
for a in (s.z_t, s.z_f, s.h, s.b):
    hs.update(a.tobytes())
np.savez(os.path.join(here, "light_y_%s.npz" % tag), z_t=s.z_t, z_f=s.z_f, h=s.h, b=s.b)
print("%s: %.1f s, sha256 %s" % (tag, t, hs.hexdigest()))
