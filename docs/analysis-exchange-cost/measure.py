"""
With the lateral exchange's cost (rows "new", `exchange_cost = "dissipative"`, terms as set by TERMS)
and without it (rows "old", as at 493d785), does any root with phi > 1, Q_c < 0 or a water surface below
the level it drains to remain? The harness of docs/analysis-floodplain-row-at-level/measure.py, the same
cases, modes and starts; its new rows replaced by the exchange cost.

Cases: the light Y (docs/analysis-creek-backflow/persist.py; Beaver Creek nodes 5-9, the larger
tributary 0-4, trunk 10-14), junction "level" and "energy", base level raised +0.5, +0.75, +1.0 m above
the outlet node's normal water surface; and Beaver Creek alone (docs/analysis-creek-backflow/
outlet_alone.py) raised +0.25, +0.5, +0.75, +1.0 m. No floor. Modes: fit None split None; fit None split
"fitted"; fit 10/3 (the split weight carried); fit 10/3 depth_weight "modal".
Starts (each a solve_flow, store=False, from the state as set):
  solver    the solver's own (the state's depths, sigma of the divided split)
  divided   the divided channel's solution of the same case (same fit, no floor), sigma of its split
  h*1.1, h*0.9, h wavy (h (1 + 0.1 sin(k + 0.5))), sigma*3 (the solver's h, three times the split)
  old root  (new rows only) the old rows' solution from the solver's start
Printed per solve: converged and iterations (modal: passes); at the last node above each level (the
creek's 9 and the larger tributary's 4 under "level", the outlet 14, the creek alone's 4): phi, and the
water surface less the level it drains to (the trunk's water surface at 10, or the level given); over
all wet nodes the largest phi and the smallest Q_c; with the new rows the sections' split s_v and the
floodplain's Froude number there (u_f / (g y)**(1/2)).
Run from this folder: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow python measure.py [head|route|both]
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
TERMS = {"head": ("head",), "route": ("route",)}.get(sys.argv[1] if len(sys.argv) > 1 else "both",
                                                     ("head", "route"))
from persist import build
from outlet_alone import creek

MODES = (("fit None, split None", None, None, None), ("fit None, split fitted", None, "fitted", None),
         ("fit 10/3", 10 / 3, None, None), ("fit 10/3, modal", 10 / 3, None, "modal"))


def make(case, rise, split, depth, new):
    if case == "alone":
        s, level = creek(split, rise)
    else:
        net, s = build(case, split, depth)
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    s.split_weight, s.depth_weight = split, depth
    s.exchange_cost = "dissipative" if new else None
    s._exchange_terms = TERMS
    return s


def sections(s, h, sig):
    """s_v (the sections' split, solved from the floodplain's row at each level) and the floodplain's
    Froude number u_f / (g y)**(1/2) at each level section (new rows)."""
    ends = s._level_ends_two()
    sv = s._level_start_two(h, sig)
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    out = []
    for u, v in zip(ends, sv):
        o = s._out
        hL = (float(s.water_level) - (s.z_bl - Hp[o])) if u == o else h[s._down[u]]
        one = slice(u, u + 1)
        G = s._geometry_two(np.array([hL]), Hp[one], s.b[one], s._Bn[one])
        y = G["y"][0]
        Fr = np.sqrt(G["g2"][0]) * abs(v) / np.sqrt(s.g * y) if y > 0 else 0.0
        out.append("%d: s_v %+.3e Fr_f %.3f" % (u, v, Fr))
    return "; ".join(out)


def report(s, o, case, level_given):
    h = o["h"]
    sig = s._sig_trial
    phi, Qc, ws = o["floodplain_share"], o["discharge_channel"], o["water_surface"]
    wet = s._Qn > 0
    if case == "alone":
        last = [(4, level_given)]
    else:
        last = [(9, ws[10]), (14, level_given)]
        if case == "level":
            last.insert(1, (4, ws[10]))
    txt = " ".join("phi%d %.3f ws%d-lvl %+.4f" % (u, phi[u], u, ws[u] - lv) for u, lv in last)
    txt += " | max phi %.3f min Qc %+.3f" % (np.max(phi[wet]), np.min(Qc[wet]))
    txt += " | min phi %+.3f" % np.min(phi[wet])
    return txt


def run(case, rise, tag, fit, split, depth, new, start, old_root=None):
    s = make(case, rise, split, depth, new)
    level_given = float(s.water_level)
    k = np.arange(s._n)
    if start == "divided":
        s.flow_parts = "divided"
        try:
            s.solve_flow(stability_floor=None, friction_fit=fit, store=True)
        except RuntimeError:
            return "divided start FAILED"
        s.flow_parts, s._sig = "two", None
    elif start in ("h*1.1", "h*0.9", "h wavy"):
        f = {"h*1.1": 1.1, "h*0.9": 0.9, "h wavy": 1.0 + 0.1 * np.sin(k + 0.5)}[start]
        s.h = s.h * f
    elif start == "sigma*3":
        s._sig = 3.0 * s._sigma_dcm(s.h, s.z_f - s.z_t, s.b)
    elif start == "old root":
        if old_root is None:
            return "no old root"
        s.h, s._sig = old_root[0].copy(), old_root[1].copy()
    try:
        o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    except RuntimeError as e:
        return "FAILED (%s)" % str(e)[:50]
    it = s.last_modal_passes if depth == "modal" else s.last_flow_iterations
    return "it %3d | %s" % (it, report(s, o, case, level_given)), (o["h"].copy(), s._sig_trial.copy())


if __name__ == "__main__":
    print(__doc__)
    STARTS = ("solver", "divided", "h*1.1", "h*0.9", "h wavy", "sigma*3")
    for case, rises in (("level", (0.5, 0.75, 1.0)), ("energy", (0.5, 0.75, 1.0)),
                        ("alone", (0.25, 0.5, 0.75, 1.0))):
        for rise in rises:
            print("\n=== %s, base level +%.2f m" % (case, rise), flush=True)
            for tag, fit, split, depth in MODES:
                print("  -- %s" % tag, flush=True)
                old_root = None
                for new in (False, True):
                    for start in STARTS + (("old root",) if new else ()):
                        r = run(case, rise, tag, fit, split, depth, new, start, old_root)
                        if isinstance(r, tuple):
                            r, state = r
                            if not new and start == "solver":
                                old_root = state
                        print("    %s %-8s %s" % ("new" if new else "old", start, r), flush=True)
