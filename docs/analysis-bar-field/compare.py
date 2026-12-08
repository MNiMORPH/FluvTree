"""One table of the key numbers of every analyzed run, read from derived/*.out (analyze.py).

Run: /home/awickert/anaconda3/envs/anuga/bin/python -I compare.py > summary.out
Columns (definitions in analyze.py's docstring; G = 0.25 and 0.88, depth-averaged flow direction):
  h50 median depth [mm]; Fr50 median Froude; ratio50 median tau / rho g h S; qratio load-weighted
  ratio; phi_up50 median flow angle up the flank on margins [deg]; req50 median needed angle [deg];
  climb share of margin cells with the flow climbing the flank; f2 share where advection is within a
  factor of two of the gravity term; corrEz corr(Exner tendency, detrended bed); cx fitted
  down-valley migration speed [mm/s of solids, lab-equivalent].
"""
import glob
import re

print(__doc__)


def grab(txt, pat, i=0, cast=float):
    m = re.findall(pat, txt)
    return cast(m[i]) if len(m) > i else float("nan")


hdr = "%-34s %5s %5s %7s %6s | %8s %5s %6s %6s | %8s %5s %6s %6s | %6s %8s" % (
    "run", "h50", "Fr50", "ratio50", "qratio", "phiup50", "req", "climb", "f2", "phiup50", "req", "climb", "f2",
    "corrEz", "cx mm/s")
print(hdr)
print("%-34s %26s | %31s | %31s |" % ("", "", "G = 0.25", "G = 0.88"))
for f in sorted(glob.glob("derived/*.out")):
    t = open(f).read()
    lam = grab(t, r"scale ([\d.]+) dx")
    row = [grab(t, r"depth h \[mm\] p10/25/50/75/90:\s+\S+ \S+ (\S+)"),
           grab(t, r"Froude:\s+\S+ \S+ (\S+)"),
           grab(t, r"ratio p10/25/50/75/90:\s+\S+ \S+ (\S+)"),
           grab(t, r"over the window = (\S+)")]
    for i in (0, 1):
        row += [grab(t, r"phi_up \[deg\]\s+p10/25/50/75/90:\s+\S+ \S+ (\S+)", i),
                grab(t, r"phi_req = asin\(G \|dz/dy\|\) \[deg\] p10/25/50/75/90:\s+\S+ \S+ (\S+)", i),
                grab(t, r"phi_up > 0 \(flow climbs, opposing gravity\): (\S+);", i),
                grab(t, r"within a factor of two \(0.5 <= A/\(-Gy\) <= 2\): (\S+)", i)]
    row += [grab(t, r"corr\(E, z'\) = (\S+);"), grab(t, r"c_x = -a2 = (\S+) m/s") * 1e3 / max(lam, 1) ** 0.5]
    print("%-34s %5.2f %5.2f %7.3f %6.3f | %8.1f %5.2f %6.3f %6.3f | %8.1f %5.2f %6.3f %6.3f | %6.3f %8.3f" % (
        (f[8:-4],) + tuple(row)))
