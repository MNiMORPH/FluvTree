"""
The marching matrix of one reach of the two-flow rows (flow_parts="two") at the
solver's start (normal depth at the local slope, the divided split) of a fixed-channel
case: rows j (the channel's, reach below node j) and n + j + 1 (the floodplain's of
the same reach), their coefficients on nodes j and j + 1; eigenvalues of
T = -M_up^-1 M_down, the amplification per node marching upstream. Variants: fit None
and 10/3; no floor, floor per part, and floor per part with the floodplain row's
weight mirrored (``_floor_floodplain_half = False``, the first build).
Run: PYTHONPATH=../../src:../../tests python eig.py F_break 10 500,1500
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
name, dx = sys.argv[1], float(sys.argv[2])
nodes = [int(v) for v in sys.argv[3].split(",")]
print(__doc__)
for fit in (None, 10 / 3):
    for fl, half in ((None, True), (0.1, True), (0.1, False)):
        s, x = C.solver(C.CASES[name], dx)
        s._outlet_fit = True
        s._energy_floor, s._friction_fit = fl, fit
        s._floor_floodplain_half = half
        s.flow_parts = "two"
        s._take_state()
        h = s.h.copy(); sig = s._sigma_start(h); s._floor_anchor = h.copy()
        J = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b, True)[1].toarray()
        n = h.size
        for j in nodes:
            r = [j, n + j + 1]
            T = -np.linalg.solve(J[np.ix_(r, [j, n + j])], J[np.ix_(r, [j + 1, n + j + 1])])
            print("fit %-6s floor %-5s floodplain row %-9s node %4d x %7.0f m: eigenvalues %s" % (
                fit and "10/3", fl, "1/2" if (half and fl) else "mirrored" if fit else "1/2",
                j, x[j], np.array2string(np.linalg.eigvals(T), precision=4)))
