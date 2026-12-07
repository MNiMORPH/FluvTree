"""F_jump, nodes 10 m apart, floor 0.1 and fitted weight, at the given reliefs: where the
flow solve fails. The solve with the floor is repeated from its own answer, the floor's
anchor at that answer, until the depths move by less than the tolerance (``_flow_only``);
printed for each pass: whether Newton converged, its iterations, its last residual, and how
far the depths moved from the pass before, with the node of the largest move.
Run from the worktree root."""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import relief_cases as R                                    # noqa: E402

case = R.M.CASES["F_jump"]
for rel in [float(v) for v in sys.argv[1].split(",")]:
    s, x = R.solver(case, 10.0, "plain", rel)
    s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, 10.0 / 3.0, True
    orig, passes = s._flow_once, []

    def once(h, tol=1e-9, max_iter=40, _o=orig):
        it = [0]
        rows = s._energy_rows

        def counting(*a, **k):
            if len(a) > 4 and a[4] is True or k.get("partials") or (len(a) == 5 and a[-1] is True):
                pass
            it[0] += 1
            return rows(*a, **k)
        s._energy_rows = counting
        try:
            h2, ok = _o(h, tol, max_iter)
        finally:
            s._energy_rows = rows
        G = s._energy_rows(s.z_t, s.z_f, h2, s.b)[0]
        passes.append((ok, it[0], float(np.max(np.abs(G))), int(np.argmax(np.abs(G))), h, h2))
        return h2, ok
    s._flow_once = once
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h, ok = s._flow_only(tol=1e-9, max_iter=200)
    H = s.z_f - s.z_t
    print("relief %.3f: converged %s after %d passes" % (rel, ok, len(passes)))
    for k, (okk, n, res, j, h0, h1) in enumerate(passes[:6] + passes[-4:] if len(passes) > 10 else passes):
        mv = np.abs(h1 - h0)
        jm = int(np.argmax(mv))
        print("  pass: Newton %s, %3d residual evaluations, residual %.2e at node %d (x %.0f m, h %.4f, over the bank %+.4f); "
              "moved %.2e at node %d (x %.0f m, h %.4f -> %.4f)" % (okk, n, res, j, x[j], h1[j], h1[j] - H[j], mv[jm], jm,
                                                                    x[jm], h0[jm], h1[jm]))
