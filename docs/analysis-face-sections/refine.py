"""Grid refinement of a transient: gravel river, supply x 2, 8 steps of 250 yr, on
cells of 1 km, 500 m and 250 m.  Three models: 'upstream cell', the evolving-channel
solver of commit 45848f9 (sediment of a face from the cell above it alone; trapezoid
rule in the energy equation); 'face', the solver of this tree; 'FV', the self-formed
finite-volume solver on backward Euler.  Xi = 1, banks responding in 1e-6 yr.
Printed: floodplain (FV: bed) elevation [m] at x = 0, 1, ..., 5 km, per model and
cell length; then the head elevation extrapolated to zero cell length from the two
finest grids, taking the error as proportional to the cell length, and each model's
difference from its own extrapolation on the 1-km grid."""
import sys, subprocess, tempfile, importlib.util, warnings
import numpy as np
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as Face
src = subprocess.check_output(["git", "show", "45848f9:src/fluvtree/solvers/evolving_channel.py"]).decode()
f = tempfile.NamedTemporaryFile("w", suffix=".py", delete=False); f.write(src); f.close()
spec = importlib.util.spec_from_file_location("evolving_channel_45848f9", f.name)
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
print(__doc__)
print("this tree: git", subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip(), "\n")
r0 = RIVERS["gravel"]; out = {}
dx0 = r0["X"][1] - r0["X"][0]; xbl = r0["X"][-1] + dx0
for m in (1, 2, 4):
    r = dict(r0); r["X"] = np.arange(0, xbl - 0.5 * dx0 / m, dx0 / m)
    k_w = k_w_for_widening_time(r, 1e-6)
    for lab, C in (("upstream cell", mod.EvolvingChannelSolver), ("face", Face), ("FV", None)):
        rn = net(r, 2.0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if C is None:
                s = FiniteVolumeSolver(rn, r["c"])
                for k in range(8):
                    s._zold2 = None; s.evolve(nt=1, dt=250 * YR, step_control=False)
                z = rn.get_segment_field(0, "z")
            else:
                s = C(rn, r["c"], Xi=1.0, k_w=k_w); s.evolve(8, 250 * YR); z = s.z_f
        out[lab, m] = z[::m][:6].copy()
for lab in ("upstream cell", "face", "FV"):
    for m in (1, 2, 4):
        print(f"{lab:>13} {dx0 / m:>6g} m:", " ".join("%8.3f" % v for v in out[lab, m]))
print()
for lab in ("upstream cell", "face", "FV"):
    lim = 2 * out[lab, 4][0] - out[lab, 2][0]
    print(f"{lab:>13}: head extrapolated {lim:8.3f} m; on 1-km cells {out[lab, 1][0] - lim:+7.3f} m")
