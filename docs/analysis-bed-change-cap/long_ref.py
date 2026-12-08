"""Step 3b's reference: the two long runs of long_cost.py (cap off) in shorter equal steps, 1/k of a
year each (k given), to see which of the cap-off and cap-on answers is nearer the step-converged one:
head valley-mean rise, cells with no channel, parts, time; max |z_t - z_t of the cap-off and cap runs|.
Run: python long_ref.py [sand|gravel] k"""
import os, sys, time, pickle, warnings
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import long_cost as LC
D = LC.D
warnings.simplefilter("ignore")
which, k = sys.argv[1], int(sys.argv[2])
if which == "sand":
    s, years = D._sand_river(2.0), 20
else:
    s, years = D._filling_river()[0], 12
s.max_parts = None
m0 = D._valley_mean(s).copy()
t0, parts = time.time(), 0
for _ in range(years * k):
    s.evolve(1, LC.YR / k)
    parts += s.last_substeps
o = dict(rise=float(D._valley_mean(s)[0] - m0[0]), zt=s.z_t.copy(), closed=int(s._closed.sum()),
         parts=parts, time=time.time() - t0)
pickle.dump(o, open(os.path.join(HERE, "results", "longref_%s_%d.pkl" % (which, k)), "wb"))
print("%s, %d steps of 1/%d yr: parts %d, %.1f s, head valley-mean rise %.4f m, cells with no channel %d"
      % (which, years * k, k, parts, o["time"], o["rise"], o["closed"]))
for a in ("off", "0.1", "0.05"):
    p = os.path.join(HERE, "results", "long_%s_%s.pkl" % (which, a))
    if os.path.exists(p):
        r = pickle.load(open(p, "rb"))
        print("   against cap %s: max |z_t difference| %.4f m (rise %.4f)" % (a, np.max(np.abs(r["zt"] - o["zt"])), r["rise"]))
