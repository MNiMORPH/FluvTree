"""
Generate the gravel-river TRANSIENT golden reference from stable GRLP.

Fixed, re-runnable code (run it to regenerate ``grlp_transient_reference.npz``):

    PYTHONPATH=src python tests/golden/generate_grlp_transient_reference.py \
        [path/to/GRLP/repository] [commit]

GRLP is taken from its git repository at a fixed commit (default ``~/models/GRLP``
at ``366fb3e``, GRLP 2.1.0 plus 194 commits, the commit of
``tests/gravel_river/reference.npz``), exported with ``git archive`` into a
temporary directory and imported from there, so that local edits in the working
tree of the repository cannot enter the reference.

The rivers are the topologies of ``tests/gravel_river/topologies.py``. Each
starts from its GRLP steady state as stored in ``tests/gravel_river/
reference.npz`` (which this script checks it reproduces), and at t = 0 either:

- ``baselevel``: base level falls by ``DZ_BL`` (all four topologies), or
- ``supply``: the supply of every channel head is multiplied by
  ``SUPPLY_FACTOR``, i.e. the head slope by ``SUPPLY_FACTOR**(6/7)``
  (``single_segment`` and ``asymmetric_Q_confluence``).

GRLP integrates with BDF2 (``set_time_integration(2)``), Picard to
``PICARD_TOL``, steps of ``DT``. Profiles are stored after each of the
intervals ``CHUNKS`` (numbers of steps). GRLP's ``evolve`` starts every call with
one backward-Euler step (it keeps no history between calls), so each interval
begins with one Euler step and continues with BDF2; a test reproduces this by
starting a new solver for each interval.
"""

import datetime
import os
import subprocess
import sys
import tarfile
import tempfile
import io

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gravel_river"))
from topologies import SPECS, widths, S0, Z_BL   # noqa: E402

DT = 3.15e8                                 # s (10 yr of 3.15e7 s)
CHUNKS = np.array([1, 4, 15, 30, 50])       # steps per stored interval
PICARD_TOL = 1.0e-8                         # m
DZ_BL = 10.0                                # m
SUPPLY_FACTOR = 2.0
CASES = {
    "baselevel": list(SPECS),
    "supply": ["single_segment", "asymmetric_Q_confluence"],
}
OUT = os.path.join(HERE, "grlp_transient_reference.npz")


def export_grlp(repo, commit, dest):
    full = subprocess.run(["git", "-C", repo, "rev-parse", commit + "^{commit}"],
                          capture_output=True, text=True, check=True).stdout.strip()
    blob = subprocess.run(["git", "-C", repo, "archive", full, "grlp"],
                          capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
        tar.extractall(dest)
    return full


def steady_from_golden(name):
    ref = np.load(os.path.join(HERE, "..", "gravel_river", "reference.npz"))
    return np.split(ref["%s__z" % name], np.cumsum(ref["%s__lengths" % name])[:-1])


def grlp_network(grlp, spec, z):
    n = len(spec["x"])
    n_heads = sum(1 for i in range(n) if not spec["up"][i])
    net = grlp.Network()
    net.initialize(
        x_bl=spec["x_bl"], z_bl=Z_BL, S0=[S0] * n_heads, Q_s_0=None,
        upstream_segment_IDs=spec["up"], downstream_segment_IDs=spec["down"],
        x=[xi.copy() for xi in spec["x"]], z=[zi.copy() for zi in z],
        Q=[qi.copy() for qi in spec["Q"]], B=widths(spec))
    net.set_time_integration(2)
    net.set_iteration_tolerance(PICARD_TOL)
    net.get_z_lengths()
    return net, n_heads


def check_steady(grlp, name):
    """GRLP at this commit reproduces the stored steady state from a flat bed."""
    spec = SPECS[name]
    net, _ = grlp_network(grlp, spec, [np.zeros(len(x)) for x in spec["x"]])
    net.set_iteration_tolerance(1.0e-4)     # as generate_reference.py
    net.evolve_threshold_width_river_network(nt=1000, dt=3.0e10)
    z = np.hstack([lp.z for lp in net.list_of_LongProfile_objects])
    return float(np.max(np.abs(z - np.hstack(steady_from_golden(name)))))


def transient(grlp, name, case):
    spec = SPECS[name]
    net, n_heads = grlp_network(grlp, spec, steady_from_golden(name))
    if case == "baselevel":
        net.set_z_bl(Z_BL - DZ_BL)
    else:
        net.set_Qs_input_upstream(S0=[S0 * SUPPLY_FACTOR ** (6 / 7.0)] * n_heads)
    out = []
    for n in CHUNKS:
        net.evolve_threshold_width_river_network(nt=int(n), dt=DT)
        out.append(np.hstack([lp.z.copy() for lp in net.list_of_LongProfile_objects]))
    return np.array(out)


def main():
    repo = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/models/GRLP")
    commit = sys.argv[2] if len(sys.argv) > 2 else "366fb3e"
    with tempfile.TemporaryDirectory() as tmp:
        full = export_grlp(repo, commit, tmp)
        sys.path.insert(0, tmp)
        import grlp
        assert os.path.dirname(grlp.__file__).startswith(tmp)
        version = grlp.__version__
        out = dict(dt=DT, chunks=CHUNKS, picard_tol=PICARD_TOL, dz_bl=DZ_BL,
                   supply_factor=SUPPLY_FACTOR)
        for name in SPECS:
            err = check_steady(grlp, name)
            print("%s: steady state from a flat bed vs gravel_river/reference.npz: "
                  "max |dz| = %.3e m" % (name, err))
            if err > 1e-9:
                raise RuntimeError("this GRLP does not reproduce the stored steady state")
        for case, names in CASES.items():
            for name in names:
                z = transient(grlp, name, case)
                out["%s__%s__z" % (case, name)] = z
                print("%s / %s: largest change from the steady state %.3f m"
                      % (case, name, np.max(np.abs(z[-1] - np.hstack(steady_from_golden(name))))))
        out.update(
            provenance__model=np.array("GRLP (gravel-river long profile) %s, "
                                       "Network.evolve_threshold_width_river_network, BDF2"
                                       % version),
            provenance__git_commit=np.array(full),
            provenance__source=np.array("git archive of %s at %s (working tree not used)"
                                        % (repo, full)),
            provenance__generator=np.array(
                "tests/golden/generate_grlp_transient_reference.py"),
            provenance__date=np.array(datetime.date.today().isoformat()),
            provenance__inputs=np.array(
                "topologies: tests/gravel_river/topologies.py; initial state: "
                "tests/gravel_river/reference.npz; dt=%g s; chunks=%s steps; "
                "Picard tol=%g m; base-level fall %g m; supply x%g (head slope x%g**(6/7)); "
                "cases %s" % (DT, list(CHUNKS), PICARD_TOL, DZ_BL, SUPPLY_FACTOR,
                              SUPPLY_FACTOR, CASES)),
        )
        np.savez(OUT, **out)
    print("wrote %s (GRLP %s, %s)" % (OUT, version, full))


if __name__ == "__main__":
    main()
