"""MASCARET's full water-surface profiles for the three cases, from the unchanged
../analysis-mascaret-check/mascaret_side.py: the script is copied with its inputs
into a scratch directory, one line is added after each MASCARET run to save the
profile (x, Z at all of MASCARET's sections), and it is run there.  Its printed
output is then compared with the stored mascaret_side_output.txt, so the profiles
saved are those of the stored check.
Writes mascaret_profiles.json here.
Run: conda run -n mascaret python mascaret_profiles.py
"""
import json, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "analysis-mascaret-check")
tmp = tempfile.mkdtemp(prefix="mascaret_profiles_")
for f in os.listdir(SRC):
    if f.endswith(".json") or f in ("mascaret_side.py", "sarap_template.xcas"):
        shutil.copy(os.path.join(SRC, f), tmp)
s = open(os.path.join(tmp, "mascaret_side.py")).read()
a = "    m.delete_mascaret(); os.chdir(here)\n"
assert s.count(a) == 1
s = s.replace(a, a + "    json.dump(dict(x=xm.tolist(), z=z.tolist(), q2=q2.tolist(), level_bl=g['level_bl']),"
                     " open(f'profile_{name}.json', 'w'))\n")
open(os.path.join(tmp, "mascaret_side_saving.py"), "w").write(s)
p = subprocess.run([sys.executable, "mascaret_side_saving.py"], cwd=tmp, capture_output=True, text=True)
stored = open(os.path.join(SRC, "mascaret_side_output.txt")).read()
res = lambda t: t[t.index("\n== "):].strip()        # result lines; the header gained a line after the stored run
same = res(p.stdout) == res(stored)
print(f"scratch: {tmp}")
print(f"printed results (from the first '== ' line on) identical to stored mascaret_side_output.txt: {same}")
if not same:
    import difflib
    print("".join(list(difflib.unified_diff(res(stored).splitlines(True), res(p.stdout).splitlines(True)))[:60]))
    print(p.stderr[-2000:])
out = {n: json.load(open(os.path.join(tmp, f"profile_{n}.json")))
       for n in ("normal_flow", "drawdown", "backwater_overbank")}
for n, d in out.items():
    print(f"{n}: {len(d['x'])} sections, x {d['x'][0]:.0f} to {d['x'][-1]:.0f} m, "
          f"Z at x=0 {d['z'][0]:.4f} m, at x_bl {d['z'][-1]:.4f} m")
json.dump(dict(source="mascaret_side.py (unchanged), run by mascaret_profiles.py", identical_to_stored=same,
               cases=out), open(os.path.join(HERE, "mascaret_profiles.json"), "w"))
