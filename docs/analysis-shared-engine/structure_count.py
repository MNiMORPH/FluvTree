"""docs/analysis-door3/structure_count.py, adapted for the shared engine: the
same sort, given a source root (to count a commit unpacked elsewhere), with
base.py and engine.py counted too (engine.py wholly (b)).

    python docs/analysis-shared-engine/structure_count.py [ROOT]   (default: src)

Step 2 (7): what each solver holds, by line, in three kinds.

(a) input to a Newton solve: residual terms (flux laws, storage, sources, rates),
    their Jacobians, the fields read and the boundary rules;
(b) the solver's own time stepping, iteration, step control and history;
(c) diagnostics and output (face_state, budgets, written fields, messages).

Lines are counted per function (its docstring and comments included), from the
AST; a function is put in one kind by name (the lists below, my reading), except
each `evolve` of FiniteVolumeSolver and DiffusionSolver: its docstring (about the
stepping) is (b), its setup of sources and fields (a), and from the line where
its stepping starts, (b). Lines
outside any function (module and class docstrings, imports, constants) are
"other". Rough by design: several functions mix kinds (DiffusionSolver._assemble
carries the time terms of the stencil; EvolvingChannelSolver._system its Euler
storage terms; advection.incise_n1_step, counted (a), is the rule and its banded
direct solve together, the solve itself about 6 lines).
"""
import ast
import os
import sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else "src"

B = {
    "base.py": {"_bdf2_weights", "_restart_where_changed", "_advance_clock"},
    "engine.py": {"bdf2_weights", "newton", "euler_where_below", "march"},
    "finite_volume.py": {"_step_for_transition", "_newton", "_newton_coupled",
                         "_storage_rows", "attempt"},
    "diffusion.py": {"_newton_step", "_newton_applies", "step_weights", "history",
                     "static", "source"},
    "advection.py": {"sweep_order", "evolve", "evolve_streampower_n1"},
    "evolving_channel.py": {
        "evolve", "_march", "_newton", "_finish_step", "_settle_flow",
        "_bed_change_measure", "_split_length", "_split_pair", "_take_state",
        "_state_bytes", "solve_flow", "_flow_only", "_flow_once", "_flow_once_two",
        "_flow_two_lagged", "_sigma_start", "_sigma_scale", "_depth_scale",
        "_reference_depth", "_channel_filled", "_bank_top_crossing",
        "_lift_to_floor", "StepStalledError", "ChannelFilledError", "_reduced"},
}
C = {
    "base.py": set(),
    "engine.py": set(),
    "finite_volume.py": {"face_state", "boundary_fluxes", "stored_volume",
                         "_network_fluxes", "_write_width_fields"},
    "diffusion.py": {"face_state", "_non_finite_message", "NonFiniteBedError"},
    "advection.py": set(),
    "evolving_channel.py": {"_tell_supercritical_junctions", "stored_volume",
                            "boundary_fluxes", "_write_fields",
                            "SupercriticalJunctionWarning", "source_volume_rate"},
}
# evolve: (first line of the solver's own stepping) -- lines before it are (a)
EVOLVE_SPLIT = {"finite_volume.py": "        def attempt(z, h, sub):",
                "diffusion.py": "        for _ in range(int(nt)):"}

for name in ("base.py", "engine.py", "finite_volume.py", "diffusion.py",
             "advection.py", "evolving_channel.py"):
    path = os.path.join(ROOT, "fluvtree", "solvers", name)
    if not os.path.exists(path):
        print("%-20s (none)" % name)
        continue
    lines = open(path).read().split("\n")
    kind = ["other"] * len(lines)
    tree = ast.parse("\n".join(lines))

    def mark(node):
        for ch in ast.iter_child_nodes(node):
            if isinstance(ch, ast.ClassDef) and ch.name.endswith("Solver"):
                mark(ch)
            elif isinstance(ch, (ast.FunctionDef, ast.ClassDef)):
                k = "b" if ch.name in B[name] else "c" if ch.name in C[name] else "a"
                rng = range(ch.lineno - 1 - len(ch.decorator_list), ch.end_lineno)
                if ch.name == "evolve" and name in EVOLVE_SPLIT:
                    split = next(i for i in rng if lines[i] == EVOLVE_SPLIT[name])
                    doc_end = ch.body[0].end_lineno           # the docstring
                    for i in rng:
                        kind[i] = "a" if doc_end <= i < split else "b"
                    continue
                for i in rng:
                    kind[i] = k
                # nested functions keep their own kind where named
                for sub in ast.walk(ch):
                    if isinstance(sub, ast.FunctionDef) and sub is not ch \
                            and sub.name in B[name]:
                        for i in range(sub.lineno - 1, sub.end_lineno):
                            kind[i] = "b"
    mark(tree)
    n = {k: sum(1 for i, x in enumerate(kind) if x == k and lines[i].strip())
         for k in ("a", "b", "c", "other")}
    tot = sum(n.values())
    print("%-20s non-blank %5d: (a) %5d (%2.0f %%)  (b) %5d (%2.0f %%)  "
          "(c) %4d  other %4d" % (name, tot, n["a"], 100 * n["a"] / tot, n["b"],
                                  100 * n["b"] / tot, n["c"], n["other"]))
