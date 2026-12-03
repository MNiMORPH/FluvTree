"""A free prediction of the stability limit derived in docs/NOTE-velocity-head-fade.md.

The standard step with the fitted friction weight psi(r), r = kappa L S / h,
damps a departure of the depth from the node below to the node above when
    Fr^2 < Psi(r) = (r / 2) coth(r / 2)
(with all of the velocity head, rectangular section, friction slope as h^(-10/3)).
Here: for the seven uniform cases on nodes 1,000, 100 and 10 m apart, Fr^2 and
Psi(r) at normal flow, and whether the flow-only solve with the fitted weight
and NO fading reached one answer from two starts in scorecard_output.txt (the
"fit" rows; that file was written before this limit was derived).
Run: PYTHONPATH=src:tests python docs/analysis-fixed-channel/stability_limit.py"""
import os, re, numpy as np
import mixed_regime_cases as C
print(__doc__)
here = os.path.dirname(os.path.abspath(__file__))
seen, name = {}, None
for line in open(os.path.join(here, "scorecard_output.txt")):
    m = re.match(r"^([A-Z]_[\w.]*): ", line)
    if m: name = m.group(1)
    m = re.match(r"\s+dx\s+(\d+) fit\s+conv (\w+)\s+a-b (\S+)", line)
    if m: seen[(name, float(m.group(1)))] = m.group(2) == "yy" and float(m.group(3)) < 1e-6
sec = C.gravel_section(); agree = total = 0
print("case        dx [m]   Fr^2     r        Psi(r)   predicted   observed")
for name, case in C.CASES.items():
    if not name.startswith("U_"): continue
    Fr = float(name[4:]); h = ((C.Q0 / C.B0) ** 2 / (C.G * Fr * Fr)) ** (1 / 3.0)
    S = sec.S(h, C.DEEP, C.B0, C.VALLEY, C.Q0)
    for dx in (1000.0, 100.0, 10.0):
        r = 10.0 / 3.0 * dx * S / h; Psi = 0.5 * r / np.tanh(0.5 * r)
        pred = Fr * Fr < Psi; obs = seen[(name, dx)]; total += 1; agree += pred == obs
        print("%-10s %6g   %6.4f   %8.3f %8.3f   %-9s   %s" % (name, dx, Fr * Fr, r, Psi, "damps" if pred else "grows", "one answer" if obs else "NOT one answer"))
print("prediction and observation agree in %d of %d" % (agree, total))
