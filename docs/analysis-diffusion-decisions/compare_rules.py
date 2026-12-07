"""Item 1, before the fold: the two valley-wall caps, compared on the closures alone.

DiffusionSolver width_mode="capped" (closures.base.sediment_discharge_capped):
    Q_s = the larger in magnitude of sediment_discharge(Q, S) and
          sediment_discharge_fixed_width(Q, S, B)
FiniteVolumeSolver (valley_confined=True, no imposed width, _width_and_flux):
    b = min(channel_width(Q, S), B);  Q_s = sediment_discharge_fixed_width(Q, S, b)

For each closure, over Q, S and the ratio B / b_thr (b_thr the self-formed width) from
1e-16 to 1e3, prints (1) the largest relative difference where both pick the same regime,
(2) the ratios at which they pick different regimes.
Usage: python compare_rules.py <src dir>"""
import sys
sys.path.insert(0, sys.argv[1])
import numpy as np
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure
from fluvtree.width import select_channel_width

closures = {
    "sand": SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0),
    "sand R_h": SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True),
    "gravel WP": GravelClosure(D=0.03),
    "gravel WP R_h": GravelClosure(D=0.03, hydraulic_radius=True),
    "gravel WP tapered": GravelClosure(D=0.03, transport_law="wong_parker_tapered"),
    "gravel Parker 1990": GravelClosure(D=0.03, transport_law="parker_1990"),
    "gravel Wilcock-Crowe": GravelClosure(D=0.03, transport_law="wilcock_crowe"),
}
ratios = np.logspace(-16, 3, 1901)
print("ratio grid: B / b_thr from %g to %g, %d values" % (ratios[0], ratios[-1], ratios.size))
for name, c in closures.items():
    worst, disagree = 0.0, []
    for Q in (10.0, 1000.0, 20000.0):
        for S in (1e-5, 2e-4, 3e-3, 6e-2):
            b_thr = c.channel_width(Q, S)
            B = ratios * b_thr
            thr = c.sediment_discharge(Q, S)
            wall = c.sediment_discharge_fixed_width(Q, S, B)
            rule_max = np.where(np.abs(wall) > np.abs(thr), wall, thr)
            b, wb = select_channel_width(B, np.full(B.shape, b_thr))
            rule_min = c.sediment_discharge_fixed_width(Q, S, b)
            max_wall = np.abs(wall) > np.abs(thr)
            # a tie (B = b_thr: both fluxes equal) is not a disagreement
            same = (max_wall == wb) | (np.abs(rule_max - rule_min) <= 1e-12 * np.abs(rule_min))
            with np.errstate(divide="ignore", invalid="ignore"):
                rel = np.abs(rule_max - rule_min) / np.abs(rule_min)
            rel = rel[same & np.isfinite(rel)]
            if rel.size:
                worst = max(worst, float(rel.max()))
            if (~same).any():
                r = ratios[~same]
                disagree.append((Q, S, float(r.min()), float(r.max()), int((~same).sum()),
                                 float(np.nanmax(np.abs(rule_max - rule_min)[~same]
                                                 / np.abs(rule_min)[~same]))))
    print("%-22s same regime: max rel diff %.3e" % (name, worst))
    for Q, S, lo, hi, n, d in disagree:
        print("    regimes differ at Q %g S %g for B/b_thr in [%.3g, %.3g] (%d ratios), "
              "max rel diff there %.3g" % (Q, S, lo, hi, n, d))
