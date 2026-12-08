"""pytest plugin for the bite check: the evolving channel and the diffusion
solver as they were before the zero-discharge limits: the methods that the
change touched are taken from the sources of commit c1766d8 (git show), all
else as it is."""
import subprocess
import types

import fluvtree.solvers.diffusion as diffusion
import fluvtree.solvers.evolving_channel as evolving_channel

ROOT = "/home/awickert/models/FluvTree-backwater"
TOUCHED = {
    "DiffusionSolver": ("_assemble",),
    "EvolvingChannelSolver": ("_from_reach", "_section", "_floor_raw", "_floor_table",
                              "_section_with_partials", "_fitted_weight", "_faces", "_system",
                              "_energy_rows", "_flow_only", "_newton", "_take_state",
                              "_read_initial_channel"),
}
for module, cls in ((diffusion, "DiffusionSolver"), (evolving_channel, "EvolvingChannelSolver")):
    path = "src/fluvtree/solvers/%s.py" % module.__name__.rsplit(".", 1)[1]
    source = subprocess.run(["git", "show", "c1766d8:" + path], cwd=ROOT,
                            capture_output=True, text=True, check=True).stdout
    old = types.ModuleType(module.__name__ + "_before")
    exec(compile(source, path, "exec"), old.__dict__)
    new_cls, old_cls = getattr(module, cls), getattr(old, cls)
    for name in TOUCHED[cls]:
        setattr(new_cls, name, vars(old_cls)[name])
