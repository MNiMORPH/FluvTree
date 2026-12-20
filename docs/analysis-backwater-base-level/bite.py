"""
Show that each test of tests/test_backwater_base_level.py bites: break the new
code path (src/fluvtree/solvers/finite_volume.py; P1 and P2:
src/fluvtree/processes/alluvial.py) one way at a time, run the tests, restore
the file, and check that it is byte for byte what it was.

Run from the worktree root, on a clean tree:
    PYTHONPATH=src python docs/analysis-backwater-base-level/bite.py
"""
import subprocess
import sys

SOLVER = "src/fluvtree/solvers/finite_volume.py"
PROCESS = "src/fluvtree/processes/alluvial.py"
BREAKS = [
    ("B1 the level as z_bl + (level_0 - z_bl_0): one rounding off at a constant history",
     "hyd.water_level = level_0 + (self.z_bl - z_bl_0)",
     "hyd.water_level = self.z_bl + (level_0 - z_bl_0)"),
    ("B2 the water surface at base level does not move with the bed",
     "            elif level_0 is not None:\n",
     "            elif False:\n"),
    ("B3 base_level is not taken with hydraulics",
     "            if base_level is not None:\n                self.z_bl = float(base_level(t + sub))",
     "            if base_level is not None and hyd is None:\n                self.z_bl = float(base_level(t + sub))"),
    ("B5 the level is written at the step's end, but the step is solved at the level of the call",
     "            force(sub)\n            out = attempt(z, h, sub)",
     "            force(sub)\n            keep = hyd.water_level\n"
     "            hyd.water_level = keep if level_0 is None else level_0\n"
     "            out = attempt(z, h, sub)\n            hyd.water_level = keep"),
    ("B4 water_level in time is not taken",
     "            if water_level is not None:\n                hyd.water_level = float(water_level(t + sub))\n            elif",
     "            if"),
    ("P1 the process does not hand its water_level in time to the solver",
     "        return self.water_level if self.backwater else None",
     "        return None", PROCESS),
    ("P2 the process hands no base_level to the solver",
     None, None, PROCESS),
]

for name, old, new, *path in BREAKS:
    PATH = path[0] if path else SOLVER
    original = open(PATH).read()
    if old is None:                      # every hand-over of base_level
        old, new = "base_level=self.base_level,", "base_level=None,"
        count = 2
    else:
        count = 1
    if original.count(old) != count:
        print("%s\n    (not in the file as it stands: skipped)" % name)
        continue
    open(PATH, "w").write(original.replace(old, new))
    try:
        out = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
             "tests/test_backwater_base_level.py"], capture_output=True, text=True).stdout
    finally:
        open(PATH, "w").write(original)
    lines = out.strip().splitlines()
    print(name)
    for line in lines:
        if line.startswith("FAILED"):
            print("    " + line.split(" - ")[0])
        if line.startswith("E   ") and "assert" in line:
            print("        " + line[:110])
    print("    " + lines[-1])
print("git diff --stat (both files): %r" % subprocess.run(
    ["git", "diff", "--stat", SOLVER, PROCESS], capture_output=True, text=True).stdout)
