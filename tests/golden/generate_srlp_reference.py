"""
Generate the sand-river golden reference from stable SRLP.

Fixed, re-runnable code (run it to regenerate ``srlp_reference.npz``):

    PYTHONPATH=src python tests/golden/generate_srlp_reference.py [path/to/SRLP]

The SRLP checkout defaults to ``~/models/SRLP`` (SRLP is not pip-installed; its
``srlp/srlp.py`` is loaded from the path). The script records the checkout's git
commit, and whether its working tree was clean, inside the file it writes.

The river is SRLP's own ``Simple_Qs_example_single_channel.py`` (the set-up of
``tests/test_srlp_benchmark.py``): 180 nodes at 500 m from x = 10 km, a
discharge growing downstream, a valley width growing as x**0.2 to 250 m, sand of
1 mm, Manning's n 0.02, a critical bank stress of 2 Pa, and a head slope of
0.003 that sets the supply. It is run through SRLP's single-channel
``LongProfile`` path, with Picard iterations ``niter = 3``.

Three references:

- ``steady``: the steady profile (20 steps of 1e14 s), as in the live benchmark;
- ``supply``: from that steady profile, the supply doubled at t = 0; profiles at
  the times ``T_OUT``;
- ``baselevel``: from that steady profile, a base-level fall of ``DZ_BL`` at
  t = 0; profiles at the times ``T_OUT``.

The base-level fall is run in SRLP as the steady profile raised by ``DZ_BL`` over
a base level held at 0, which is the same problem by translation. SRLP's
single-channel Dirichlet boundary adds ``z_bl * dQ/Q`` to the last node at every
step whatever the step length (``set_bcr_Dirichlet``), so a base level other than
0 does not converge in time there (see docs/analysis-golden-tests/REPORT.md). The
stored ``baselevel__z`` is lowered back by ``DZ_BL``, so that it is the profile
over a base level at ``-DZ_BL``.

The transients are run with backward-Euler steps of ``DT_REF`` (SRLP's scheme),
short enough that the time error is far below the difference between the two
codes' spatial discretizations. The time error is estimated and stored: the same
run at ``2 * DT_REF``, and the largest difference between the two
(``<case>__time_error``, m), which for a first-order scheme is about the error of
the run at ``DT_REF``.
"""

import datetime
import importlib.util
import os
import subprocess
import sys
import warnings

import numpy as np

S0 = 0.003
BMAX = 250.0
P_XB = 0.2
D = 1e-3
N_MANNING = 0.02
C_F = 0.1
TAU_CRIT_BANK = 2.0
DX, NX, X0 = 500.0, 180, 10e3
K_XQ, P_XQ = 1.433776163432246e-05, 7 / 4.0 * 0.7
NITER = 3

DZ_BL = 10.0                                   # m, base-level fall
SUPPLY_FACTOR = 2.0
DT_REF = 1.0e6                                 # s
T_OUT = np.array([1e9, 3e9, 1e10, 3e10, 1e11])   # s

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "srlp_reference.npz")


def load_srlp(root):
    path = os.path.join(root, "srlp", "srlp.py")
    spec = importlib.util.spec_from_file_location("srlp", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module, path


def git_state(root):
    commit = subprocess.run(["git", "-C", root, "rev-parse", "HEAD"],
                            capture_output=True, text=True, check=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", root, "status", "--porcelain", "srlp/srlp.py"],
                           capture_output=True, text=True, check=True).stdout.strip()
    return commit, ("clean" if not dirty else "MODIFIED: " + dirty)


def river(srlp):
    """SRLP's Simple_Qs single-channel example, before any run."""
    lp = srlp.LongProfile()
    lp.set_niter(NITER)
    lp.set_D(D)
    lp.set_Mannings_roughness(N_MANNING)
    lp.set_Darcy_Weisbach_friction(C_F)
    lp.set_tau_crit_bank(TAU_CRIT_BANK)
    lp.basic_constants()
    lp.sediment_lumped_constants()
    lp.set_hydrologic_constants()
    lp.set_x(dx=DX, nx=NX, x0=X0)
    lp.set_z(S0=-S0, z1=0)
    lp.set_A(k_xA=1.0)
    lp.set_Q(k_xQ=K_XQ, P_xQ=P_XQ)
    lp.set_B(k_xB=BMAX / np.max(lp.x ** P_XB), P_xB=P_XB)
    lp.set_z_bl(0)
    Qs0 = lp.k_Qs * lp.Q[0] * S0 ** (5 / 6.0)
    lp.set_Qs_input_upstream(Qs0)
    lp.set_uplift_rate(0)
    return lp, Qs0


def steady(srlp):
    lp, Qs0 = river(srlp)
    lp.evolve_threshold_width_river(20, 1e14)
    return lp, Qs0


def transient(srlp, case, dt):
    """Profiles at T_OUT after the change at t = 0, steps of ``dt``."""
    lp, Qs0 = steady(srlp)
    if case == "supply":
        lp.set_Qs_input_upstream(SUPPLY_FACTOR * Qs0)
    elif case == "baselevel":
        lp.z = lp.z + DZ_BL                  # raised profile over z_bl = 0
        lp.z_ext[1:-1] = lp.z
        lp.update_z_ext_0()
    else:
        raise ValueError(case)
    out, t = [], 0.0
    for T in T_OUT:
        n = int(round((T - t) / dt))
        lp.evolve_threshold_width_river(n, dt)
        t += n * dt
        out.append(lp.z.copy() - (DZ_BL if case == "baselevel" else 0.0))
    return np.array(out)


def main():
    root = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/models/SRLP")
    srlp, path = load_srlp(root)
    commit, state = git_state(root)
    warnings.simplefilter("ignore")           # SRLP's own deprecation chatter

    lp, Qs0 = steady(srlp)
    out = dict(
        x=lp.x.copy(), Q=lp.Q.copy(), B=lp.B.copy(),
        x_bl=lp.x[-1] + (lp.x[-1] - lp.x[-2]), z_bl=0.0, S0=S0, Q_s_0=Qs0,
        k_Qs=lp.k_Qs, lambda_p=lp.lambda_p,
        D=D, n=N_MANNING, tau_crit_bank=TAU_CRIT_BANK,
        steady__z=lp.z.copy(),
        T_out=T_OUT, dt_ref=DT_REF, dz_bl=DZ_BL, supply_factor=SUPPLY_FACTOR,
    )
    for case in ("supply", "baselevel"):
        z = transient(srlp, case, DT_REF)
        z2 = transient(srlp, case, 2 * DT_REF)
        out["%s__z" % case] = z
        out["%s__time_error" % case] = np.max(np.abs(z2 - z))
        print("%s: time-error estimate (dt vs 2 dt) %.3e m" % (case, out["%s__time_error" % case]))
    out.update(
        provenance__model=np.array("SRLP (sand-river long profile), single-channel "
                                   "LongProfile.evolve_threshold_width_river"),
        provenance__source=np.array(path),
        provenance__git_commit=np.array(commit),
        provenance__git_state=np.array(state),
        provenance__generator=np.array("tests/golden/generate_srlp_reference.py"),
        provenance__date=np.array(datetime.date.today().isoformat()),
        provenance__inputs=np.array(
            "Simple_Qs_example_single_channel: S0=%g Bmax=%g P_xB=%g D=%g n=%g C_f=%g "
            "tau_crit_bank=%g dx=%g nx=%d x0=%g k_xQ=%r P_xQ=%r niter=%d; steady: 20 x 1e14 s; "
            "transients: supply x%g, base-level fall %g m (as raised profile), "
            "dt=%g s, T_out=%s s"
            % (S0, BMAX, P_XB, D, N_MANNING, C_F, TAU_CRIT_BANK, DX, NX, X0, K_XQ, P_XQ,
               NITER, SUPPLY_FACTOR, DZ_BL, DT_REF, [float(t) for t in T_OUT])),
    )
    np.savez(OUT, **out)
    print("wrote %s (SRLP %s, %s)" % (OUT, commit, state))


if __name__ == "__main__":
    main()
