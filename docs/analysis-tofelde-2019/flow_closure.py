"""
Does the flow equation close on the scanned threads with a reasonable bed
roughness? From scan_geometry.py's outputs (the local DEM of a tributary run of
the same setup; AW, 2026-12-06: the tributary scans are Savi et al.'s, a like
setup, so the thread geometry is likely statistically like Tofelde's).
For each section with a main thread: the stage at which the section carries the
discharge (scan_stage.csv: Manning-Strickler, u = 8.1 (h / k_s)^(1/6) sqrt(g h S),
k_s = 6.8 D and 2.5 D, D = 144 um; slope = the reach's mean along the thread)
against the thread's relief below its lower bar top (scan_sections.csv,
main_relief_mm). fill = greatest water depth / thread relief: 1 is a thread
full to its bar top; above 1 the water stands over the bar.
Also: the roughness k_s at which the stage would stand at the bar top, from
Q ~ k_s^(-1/6) at a fixed stage: k_s = k_s0 (Q_at_bar_top / Q)^(-6), with
Q_at_bar_top estimated from the stage solved at k_s0 by Q ~ h^(8/3) width-free
scaling of a thread of fixed shape (h^(5/3) for depth times h for width):
a rough estimate, printed as such.
Run: python flow_closure.py
"""
import numpy as np

st = np.genfromtxt("scan_stage.csv", delimiter=",", comments="#")
se = np.genfromtxt("scan_sections.csv", delimiter=",", comments="#")
D = 144e-6
relief = {round(r[0], 4): r[8] for r in se if np.isfinite(r[8])}
print(__doc__)
print("sections with a main thread: %d of %d; thread relief [mm] quartiles %.1f %.1f %.1f; width at half relief [cm] quartiles %.1f %.1f %.1f" % (
    len(relief), len(se), *np.percentile(list(relief.values()), [25, 50, 75]),
    *np.nanpercentile(se[:, 9], [25, 50, 75])))
print("%6s %-10s %4s | %-22s | %-22s | %-18s | %-16s | %-14s | %s" % (
    "Q mL/s", "law", "n", "max depth mm (q25 med q75)", "fill = depth/relief", "width cm", "velocity m/s", "Froude", "Shields"))
for Q in (95, 63):
    for law, lab, ks in ((0, "MS 6.8 D", 6.8 * D), (1, "MS 2.5 D", 2.5 * D)):
        m = (st[:, 0] == Q) & (st[:, 1] == 1) & (st[:, 2] == law)
        rows = [r for r in st[m] if round(r[3], 4) in relief]
        r = np.array(rows)
        fill = r[:, 5] / np.array([relief[round(x, 4)] for x in r[:, 3]])
        q = lambda a: "%.2f %.2f %.2f" % tuple(np.percentile(a, [25, 50, 75]))
        print("%6d %-10s %4d | %-22s | %-22s | %-18s | %-16s | %-14s | %s" % (
            Q, lab, len(r), q(r[:, 5]), q(fill), q(r[:, 6]), q(r[:, 8]), q(r[:, 9]), q(r[:, 11])))
        ks_full = ks * np.clip(fill, 1e-3, None) ** (-16.0)      # Q ~ h^(8/3) k_s^(-1/6): k_s ~ fill^(-16)
        print("       share of sections with fill within 0.5 to 2: %.2f; with fill > 1 (water over the bar top): %.2f" % (
            np.mean((fill > 0.5) & (fill < 2)), np.mean(fill > 1)))
print("Sensitivity: Q ~ k_s^(-1/6) at a fixed stage, so a factor of 2.7 in k_s (2.5 D to 6.8 D) changes the discharge a")
print("section carries by %.0f %%, and the stage by about %.0f %% (Q ~ h^(8/3)): the closure hardly depends on the roughness." % (
    100 * (2.72 ** (1 / 6) - 1), 100 * (2.72 ** (1 / 16) - 1)))
