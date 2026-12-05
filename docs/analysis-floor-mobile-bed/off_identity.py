"""
With the options off (the defaults), the solver as it stands against the
solver of a given commit (default 6b1a714, before this branch): three
mobile-bed runs made by each from the same start, and compared to the bit.
The old solver is the module of `git show <commit>:src/.../evolving_channel.py`
loaded beside the new one.
Runs (cost.py's): gravel-dyn 10 steps of 50 yr, sand-dyn 10 of 5 yr, Y 5 of
25 yr, and the held-width steep reach of steep_cases.py ("held", "jump",
10-m nodes over 500 m) 5 steps of 1 yr.
Printed per run: whether thalweg, floodplain, width and depth are equal to
the bit, and the largest absolute difference of each [m].
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/off_identity.py [commit]
"""
import importlib.util, os, subprocess, sys, tempfile, warnings
import numpy as np
import fluvtree.solvers.evolving_channel as new
import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc
import steep_cases as SC

warnings.simplefilter("ignore")
commit = sys.argv[1] if len(sys.argv) > 1 else "6b1a714"
root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
src = subprocess.run(["git", "show", commit + ":src/fluvtree/solvers/evolving_channel.py"], cwd=root,
                     capture_output=True, text=True, check=True).stdout
path = os.path.join(tempfile.mkdtemp(), "old_evolving_channel.py")
open(path, "w").write(src)
spec = importlib.util.spec_from_file_location("old_evolving_channel", path)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)


def runs(cls):
    r = D.RIVERS["sand"]
    yield "gravel-dyn", (lambda: cls(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST)), 10, 50 * E.YR
    yield "sand-dyn", (lambda: cls(D.net(r, 2.0), r["c"], Xi=0.1, k_w=D.k_w_for_widening_time(r, 0.07))), \
        10, 5 * D.YR
    yield "Y", (lambda: cls(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1, k_w=Yc._k_w(0.07))), 5, 25 * D.YR


def held_jump(cls):
    saved = SC.EvolvingChannelSolver
    SC.EvolvingChannelSolver = cls
    try:
        return SC.make("held", "jump", 10.0, 500.0)[0]
    finally:
        SC.EvolvingChannelSolver = saved


print(__doc__)
print("commit", commit)
cases = list(zip(runs(old.EvolvingChannelSolver), runs(new.EvolvingChannelSolver)))
cases.append((("held-jump", lambda: held_jump(old.EvolvingChannelSolver), 5, D.YR),
              ("held-jump", lambda: held_jump(new.EvolvingChannelSolver), 5, D.YR)))
for (name, mo, nt, dt), (_, mn, _, _) in cases:
    out = []
    for make in (mo, mn):
        s = make()
        for _ in range(nt):
            s.evolve(1, dt)
        out.append(dict(z_t=s.z_t.copy(), z_f=s.z_f.copy(), b=s.b.copy(), h=s.h.copy()))
    a, c = out
    print("%-10s %s" % (name, "  ".join("%s %s %.1e" % (k, np.array_equal(a[k], c[k]), np.max(np.abs(a[k] - c[k])))
                                       for k in a)), flush=True)
